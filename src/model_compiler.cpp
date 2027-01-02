// See model_compiler.h.

#include "model_compiler.h"
#include "chunk_parallel.h"
#include "hooks.h"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

#ifndef _WIN32
#include <cerrno>
#include <csignal>
#include <cstring>
#include <dlfcn.h>
#include <fcntl.h>
#include <spawn.h>
#include <sys/file.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __APPLE__
#include <crt_externs.h> // (a library of macOS's may not use environ itself)
#else
extern char **environ;
#endif
#endif

namespace ilike
{

namespace fs = std::filesystem;

CompilerSettings read_compiler_settings(const std::string &file)
{
  std::ifstream in(file);
  if (!in)
    ilike::stop("The file " + file + ", which says how models are compiled, cannot be read.");
  CompilerSettings settings;
  std::string line;
  while (std::getline(in, line))
  {
    if (!line.empty() && (line.back() == '\r'))
      line.pop_back();
    if (line.empty() || (line[0] == '#'))
      continue;
    const size_t space = line.find(' ');
    const std::string name = line.substr(0, space), value = (space == std::string::npos) ? "" : line.substr(space + 1);
    if (name == "compiler") settings.compiler = value;
    else if (name == "flag") settings.flags.push_back(value);
    else if (name == "library") settings.libraries.push_back(value);
    else if (name == "headers") settings.headers = value;
    else if (name == "cache") settings.cache = value;
    else if (name == "time_limit") settings.time_limit = std::atof(value.c_str());
    else
      ilike::stop("The file " + file + ", which says how models are compiled, has a line that is not known: " + line);
  }
  return settings;
}

namespace
{

// A key for a text: 128 bits (two FNV-1a sums with different starts), in hexadecimal
class Key
{
public:
  void add(const std::string &text)
  {
    for (unsigned char c : text)
      this->add_byte(c);
    this->add_byte(0); // ("a", "bc" and "ab", "c" are not the same)
    this->add_byte(1);
  }
  std::string text() const
  {
    char out[33];
    std::snprintf(out, sizeof(out), "%016llx%016llx", (unsigned long long)this->first, (unsigned long long)this->second);
    return out;
  }
private:
  void add_byte(unsigned char c)
  {
    this->first = (this->first ^ c) * 1099511628211ULL;
    this->second = ((this->second ^ c) * 1099511628211ULL) ^ (this->second >> 29);
  }
  uint64_t first = 14695981039346656037ULL, second = 0x9e3779b97f4a7c15ULL;
};

}

std::string text_key(const std::string &text)
{
  Key key;
  key.add(text);
  return key.text();
}

#ifdef _WIN32

LoadedModel::LoadedModel(const std::string &, decltype(ModelHost::foreign), std::shared_ptr<void>) : handle(NULL) {}
LoadedModel::~LoadedModel() {}
std::shared_ptr<LoadedModel> compile_model(const std::string &, const CompilerSettings &, const std::vector<std::string> &, decltype(ModelHost::foreign), const std::shared_ptr<void> &)
{
  ilike::stop("Models cannot be compiled without R on Windows yet.");
}

#else

namespace
{

std::string contents(const fs::path &file)
{
  std::ifstream in(file, std::ios::binary);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// The author's own headers that a text includes, and those that they include
void add_own_headers(const std::string &text, const std::vector<std::string> &folders, std::set<std::string> &seen, Key &key)
{
  std::istringstream lines(text);
  std::string line;
  while (std::getline(lines, line))
  {
    size_t i = line.find_first_not_of(" \t");
    if ((i == std::string::npos) || (line[i] != '#') || ((i = line.find_first_not_of(" \t", i + 1)) == std::string::npos) || (line.compare(i, 7, "include") != 0))
      continue;
    const size_t open = line.find('"', i), close = (open == std::string::npos) ? open : line.find('"', open + 1);
    if (close == std::string::npos)
      continue;
    const std::string name = line.substr(open + 1, close - open - 1);
    for (const std::string &folder : folders)
    {
      const fs::path file = fs::path(folder) / name;
      std::error_code error;
      if (!fs::is_regular_file(file, error))
        continue;
      if (seen.insert(file.string()).second)
      {
        const std::string header = contents(file);
        key.add(name);
        key.add(header);
        add_own_headers(header, folders, seen, key);
      }
      break;
    }
  }
}

[[noreturn]] void refuse_folder(const fs::path &folder, const std::string &why)
{
  ilike::stop("The folder for compiled models, " + folder.string() + ", cannot be written to (" + why + "). Free some space, or give another folder.");
}

// A file written whole or not at all: under another name first
void write_file(const fs::path &file, const std::string &text)
{
  const fs::path partial = file.string() + "." + std::to_string(getpid());
  {
    std::ofstream out(partial, std::ios::binary);
    out << text;
    out.close();
    if (!out)
    {
      const std::string why = std::strerror(errno);
      std::error_code ignored;
      fs::remove(partial, ignored);
      refuse_folder(file.parent_path(), why);
    }
  }
  std::error_code error;
  fs::rename(partial, file, error);
  if (error)
    refuse_folder(file.parent_path(), error.message());
}

// The lock of one model. It is the operating system's, on an open file, so it goes when the
// process that has it ends, in whatever way.
class Lock
{
public:
  explicit Lock(const fs::path &file)
  {
    this->descriptor = open(file.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0666);
    if (this->descriptor < 0)
      refuse_folder(file.parent_path(), std::strerror(errno));
    while (flock(this->descriptor, LOCK_EX | LOCK_NB) != 0)
    {
      // (where files cannot be locked, two processes may both build the model: a waste, but each
      // puts a whole library in place)
      if ((errno != EWOULDBLOCK) && (errno != EINTR))
        break;
      try
      {
        check_interrupt();
      }
      catch (...)
      {
        close(this->descriptor);
        throw;
      }
      std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
  }
  ~Lock() { close(this->descriptor); }
  Lock(const Lock &) = delete;
  Lock &operator=(const Lock &) = delete;
private:
  int descriptor;
};

// A program that runs as the head of a process group of its own, so that all that it starts
// can be ended with it. Destroyed while it runs (by an interrupt), it is ended.
class Process
{
public:
  Process(const std::vector<std::string> &command, const fs::path &output)
  {
    std::vector<char *> arguments;
    for (const std::string &argument : command)
      arguments.push_back(const_cast<char *>(argument.c_str()));
    arguments.push_back(NULL);
    posix_spawn_file_actions_t files;
    posix_spawnattr_t attributes;
    posix_spawn_file_actions_init(&files);
    posix_spawn_file_actions_addopen(&files, 0, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_addopen(&files, 1, output.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666);
    posix_spawn_file_actions_adddup2(&files, 1, 2);
    posix_spawnattr_init(&attributes);
    // (the signals that a front end blocks or ignores are not blocked or ignored for the compiler)
    sigset_t none, usual;
    sigemptyset(&none);
    sigemptyset(&usual);
    for (int signal : {SIGINT, SIGTERM, SIGHUP, SIGPIPE, SIGCHLD})
      sigaddset(&usual, signal);
    posix_spawnattr_setsigmask(&attributes, &none);
    posix_spawnattr_setsigdefault(&attributes, &usual);
    posix_spawnattr_setpgroup(&attributes, 0);
    posix_spawnattr_setflags(&attributes, POSIX_SPAWN_SETPGROUP | POSIX_SPAWN_SETSIGMASK | POSIX_SPAWN_SETSIGDEF);
#ifdef __APPLE__
    char **const environment = *_NSGetEnviron();
#else
    char **const environment = environ;
#endif
    const int failed = posix_spawnp(&this->id, arguments[0], &files, &attributes, arguments.data(), environment);
    posix_spawnattr_destroy(&attributes);
    posix_spawn_file_actions_destroy(&files);
    if (failed != 0)
      ilike::stop("The C++ compiler, " + command[0] + ", cannot be started (" + std::strerror(failed) + ").");
    this->running = true;
  }
  ~Process() { this->end(); }
  Process(const Process &) = delete;
  Process &operator=(const Process &) = delete;

  bool finished()
  {
    if (!this->running)
      return true;
    int status = 0;
    const pid_t answer = waitpid(this->id, &status, WNOHANG);
    if ((answer == 0) || ((answer < 0) && (errno == EINTR)))
      return false;
    this->running = false;
    // (another part of the program may have asked for it first: then what it made tells)
    this->succeeded = (answer < 0) || (WIFEXITED(status) && (WEXITSTATUS(status) == 0));
    return true;
  }
  bool success() const { return this->succeeded; }

  void end()
  {
    if (!this->running)
      return;
    kill(-this->id, SIGTERM);
    for (int i = 0; (i < 100) && !this->finished(); ++i)
      std::this_thread::sleep_for(std::chrono::milliseconds(10));
    kill(-this->id, SIGKILL); // (what is left of the group, if anything)
    while (!this->finished())
      std::this_thread::sleep_for(std::chrono::milliseconds(5));
  }

private:
  pid_t id = 0;
  bool running = false, succeeded = false;
};

// A model is compiled with its names hidden, but for one: the function below, which is added to its
// C++. With names that others can see, the system makes one of each of the static variables that the
// headers give both to ilike and to every model (the table of constants, Parameters::run_constants()):
// a model would use ilike's own, and when it is unloaded, destroy it.
const char *const hide_names = "-fvisibility=hidden";
const char *const entry_name = "ilike_loaded_model_entry";
const char *const entry_function =
  "\n// (the one name that others see: model_compiler.cpp)\n"
  "extern \"C\" __attribute__((visibility(\"default\"))) void ilike_loaded_model_entry(ilike::ModelStamp *ilike_stamp, ilike::ModelTable *ilike_table)\n"
  "{\n  ilike_model_register(ilike_stamp, ilike_table);\n}\n";

// what the compiler said, from its first error on, as far as it is likely to be read
std::string first_errors(const std::string &output)
{
  const size_t error = output.find("error:");
  size_t start = (error == std::string::npos) ? std::string::npos : output.rfind('\n', error);
  start = (start == std::string::npos) ? 0 : start + 1;
  const size_t longest = 3000;
  return output.substr(start, longest) + ((output.size() - start > longest) ? "\n..." : "");
}

// Files that are removed when this is destroyed
struct Temporary
{
  std::vector<fs::path> files;
  ~Temporary()
  {
    std::error_code ignored;
    for (const fs::path &file : this->files)
      fs::remove(file, ignored);
  }
};

void build(const fs::path &source, const fs::path &library, const CompilerSettings &settings, const std::vector<std::string> &folders)
{
  Temporary temporary;
  const fs::path made = library.string() + "." + std::to_string(getpid()), output = made.string() + ".txt";
  temporary.files = {made, output};
  std::vector<std::string> command = {settings.compiler};
  command.insert(command.end(), settings.flags.begin(), settings.flags.end());
  command.push_back(hide_names);
  for (const std::string &folder : folders)
    command.push_back("-I" + folder);
  for (const std::string &word : {std::string("-o"), made.string(), source.string()})
    command.push_back(word);
  command.insert(command.end(), settings.libraries.begin(), settings.libraries.end());

  const auto start = std::chrono::steady_clock::now();
  Process compiler(command, output);
  while (!compiler.finished())
  {
    check_interrupt();
    if ((settings.time_limit > 0.0) && (std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() > settings.time_limit))
    {
      compiler.end();
      std::ostringstream limit;
      limit << settings.time_limit;
      ilike::stop("The C++ compiler had not finished after " + limit.str() + " seconds, and was stopped.");
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(20));
  }
  std::error_code error;
  if (!compiler.success() || !fs::exists(made, error))
    ilike::stop("The model's C++ does not compile. The compiler says:\n" + first_errors(contents(output)) + "\n(The whole C++ is in " + source.string() + ".)");
  fs::rename(made, library, error);
  if (error)
    refuse_folder(library.parent_path(), error.message());
}

}

LoadedModel::LoadedModel(const std::string &file, decltype(ModelHost::foreign) foreign, std::shared_ptr<void> context_in) : handle(NULL), context(std::move(context_in))
{
  this->handle = dlopen(file.c_str(), RTLD_NOW | RTLD_LOCAL);
  if (this->handle == NULL)
  {
    const char *why = dlerror();
    ilike::stop("The compiled model cannot be loaded: " + std::string((why == NULL) ? "no reason given" : why));
  }
  try
  {
    void *const entry = dlsym(this->handle, entry_name);
    if (entry == NULL)
      ilike::stop("The library " + file + " is not a compiled model.");
    this->functions = register_model(reinterpret_cast<ModelRegister>(entry), foreign, this->context.get());
  }
  catch (...)
  {
    dlclose(this->handle);
    throw;
  }
}

LoadedModel::~LoadedModel()
{
  this->functions.reset();
  dlclose(this->handle);
}

std::shared_ptr<LoadedModel> compile_model(const std::string &text, const CompilerSettings &settings, const std::vector<std::string> &folders,
                                           decltype(ModelHost::foreign) foreign, const std::shared_ptr<void> &context)
{
  if (settings.compiler.empty() || settings.headers.empty() || settings.cache.empty())
    ilike::stop("To compile a model, the C++ compiler, the folder of ilike's headers and a folder for compiled models must be given.");

  // one folder for what is built with the same settings and headers, one name in it for each text
  Key settings_key, text_key;
  settings_key.add(settings.compiler);
  for (const std::string &flag : settings.flags) settings_key.add(flag);
  settings_key.add("libraries");
  for (const std::string &library : settings.libraries) settings_key.add(library);
  std::error_code error;
  std::map<std::string, fs::path> headers;
  for (const fs::directory_entry &file : fs::directory_iterator(settings.headers, error))
    if (file.is_regular_file())
      headers[file.path().filename().string()] = file.path();
  if (error || headers.empty())
    ilike::stop("The folder of ilike's headers, " + settings.headers + ", cannot be read, or has none.");
  for (const auto &header : headers)
  {
    settings_key.add(header.first);
    settings_key.add(contents(header.second));
  }
  text_key.add(text + entry_function);
  std::set<std::string> seen;
  add_own_headers(text, folders, seen, text_key);

  const fs::path folder = fs::absolute(settings.cache) / ("h-" + settings_key.text().substr(0, 16)), name = folder / ("model_" + text_key.text());
  const fs::path source = name.string() + ".cpp", library = name.string() + ".so";

  // (a model that is loaded is not loaded again: its library would be the same one)
  static std::mutex in_use;
  static std::map<std::string, std::weak_ptr<LoadedModel>> loaded;
  const std::lock_guard<std::mutex> guard(in_use);
  if (const std::shared_ptr<LoadedModel> model = loaded[library.string()].lock())
    return model;

  std::shared_ptr<LoadedModel> model;
  if (fs::exists(library, error))
  {
    // one that is damaged, or was built with other libraries, is built again
    try
    {
      model = std::make_shared<LoadedModel>(library.string(), foreign, context);
    }
    catch (const std::exception &)
    {
    }
  }
  if (!model)
  {
    fs::create_directories(folder, error);
    if (error)
      refuse_folder(folder, error.message());
    const bool was_there = fs::exists(library, error);
    const Lock lock(name.string() + ".lock");
    if (was_there || !fs::exists(library, error)) // (another process may have built it meanwhile)
    {
      write_file(source, text + entry_function);
      build(source, library, settings, folders);
    }
    model = std::make_shared<LoadedModel>(library.string(), foreign, context);
  }
  loaded[library.string()] = model;
  return model;
}

#endif

}
