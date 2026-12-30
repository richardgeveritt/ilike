#ifndef SAMPLERPOOL_H
#define SAMPLERPOOL_H

#include <condition_variable>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

namespace ilike
{

// a copy of a sampler, for another thread (anything but an SMC gives its own
// overload, found by the pool: SMCPath's FieldSampler)
template<class T>
T* duplicate_sampler(const T &sampler) { return static_cast<T*>(sampler.smc_duplicate()); }

// An inner sampler that a move or a path runs (T: an SMC), with a copy of it
// for each thread that needs one (A2; shared by SMCPath and SplitMergeMCMC
// since C5330). A run writes to its sampler (its starting particles, generator
// and sequencer), so runs on several threads at once each lease their own: the
// original first, with a copy made only when every one is in use (one per
// thread at most). Each run must set everything it reads, so that which one it
// gets does not change its result. What a run returns may point into the
// sampler, so it is used, and dropped, before the lease ends.
// A copy of the pool has a copy of the original, and no others.
template<class T>
class SamplerPool
{
public:
  SamplerPool() {}
  // (takes ownership; NULL: no sampler)
  explicit SamplerPool(T* original_in) { this->reset(original_in); }
  SamplerPool(const SamplerPool &another) { this->reset(another.duplicate_original()); }
  SamplerPool& operator=(const SamplerPool &another)
  {
    if (this != &another)
      this->reset(another.duplicate_original());
    return *this;
  }

  // the original (NULL if there is none)
  T* get() const { return this->original.get(); }
  explicit operator bool() const { return this->original != NULL; }

  // the original and any copies made: settings given to all of them
  void for_each(const std::function<void(T&)> &give) const
  {
    std::lock_guard<std::mutex> lock(this->mutex);
    if (this->original != NULL)
      give(*this->original);
    for (auto &copy : this->copies)
      give(*copy);
  }

  // one sampler for one run, given back when the lease ends
  class Lease
  {
  public:
    explicit Lease(const SamplerPool &pool_in) : pool(pool_in), sampler(pool_in.acquire()) {}
    ~Lease() { this->pool.release(this->sampler); }
    Lease(const Lease &another) = delete;
    Lease& operator=(const Lease &another) = delete;
    T* get() const { return this->sampler; }
    T* operator->() const { return this->sampler; }
  private:
    const SamplerPool &pool;
    T* sampler;
  };

private:

  void reset(T* original_in)
  {
    this->idle.clear();
    this->copies.clear();
    this->original.reset(original_in);
    if (original_in != NULL)
      this->idle.push_back(original_in);
  }

  T* duplicate_original() const
  {
    return (this->original != NULL) ? duplicate_sampler(*this->original) : NULL;
  }

  T* acquire() const
  {
    std::unique_lock<std::mutex> lock(this->mutex);
    if (!this->idle.empty())
    {
      T* free_one = this->idle.back();
      this->idle.pop_back();
      return free_one;
    }
    // every one is in use: wait for one, and copy it for this run (the pool
    // grows by one, so a thread waits only while the pool is growing)
    this->freed.wait(lock, [this] { return !this->idle.empty(); });
    T* source = this->idle.back();
    this->idle.pop_back();
    lock.unlock();
    std::unique_ptr<T> copy;
    try
    {
      copy.reset(duplicate_sampler(*source));
    }
    catch (...)
    {
      this->release(source); // (or the other threads would wait for ever)
      throw;
    }
    T* made = copy.get();
    lock.lock();
    this->copies.push_back(std::move(copy));
    this->idle.push_back(source);
    lock.unlock();
    this->freed.notify_one();
    return made;
  }

  void release(T* sampler) const
  {
    {
      std::lock_guard<std::mutex> lock(this->mutex);
      this->idle.push_back(sampler);
    }
    this->freed.notify_one();
  }

  mutable std::mutex mutex;
  mutable std::condition_variable freed;
  std::unique_ptr<T> original;
  mutable std::vector<std::unique_ptr<T>> copies; // (besides the original)
  mutable std::vector<T*> idle;
};

}

#endif
