// Tests the driver of the C++ compiler (../src/model_compiler.h): what it keeps, what it builds
// anew, and what happens when the compiler or the folder fails.
//
//   run_compiler <model_compiler.txt> <a folder, which is emptied>

#include "chunk_parallel.h"
#include "compiled_recipe.h"
#include "core_functions.h"
#include <algorithm>
#include <chrono>
#include <csignal>
#include <dlfcn.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>

using namespace ilike;
namespace fs = std::filesystem;

static int failures = 0;
static void check(bool passed, const std::string &what)
{
  std::cout << (passed ? "ok:     " : "FAILED: ") << what << std::endl;
  if (!passed)
    ++failures;
}

static double seconds_since(const std::chrono::steady_clock::time_point &start)
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

static void write(const fs::path &file, const std::string &text)
{
  std::ofstream(file) << text;
}

// the message of the error that it stops with
static std::string error_of(const std::function<void()> &action)
{
  try
  {
    action();
  }
  catch (const std::exception &error)
  {
    return error.what();
  }
  return "";
}

static std::vector<fs::path> files_of(const fs::path &folder, const std::string &extension)
{
  std::vector<fs::path> files;
  for (const auto &file : fs::recursive_directory_iterator(folder))
    if (file.path().extension() == extension)
      files.push_back(file.path());
  return files;
}

static fs::path work;

struct Compiled
{
  std::shared_ptr<CompiledModels> models;
  RecipeValue recipe;
};

static Compiled compiled(const CompilerSettings &settings, const std::string &more = "")
{
  const std::string text = "data { y = 1 }\nmodel {\n  prior p = density(log = cpp::f)\n  y ~ norm(theta, s)\n}\nconstants { s = 1 }\n"
                           "cpp {\n" + more + "\ndouble f(const Parameters &parameters) { return dnorm(parameters[\"theta\"][0], 0.0, parameters[\"sd\"][0]); }\n}\n";
  Compiled result = {std::make_shared<CompiledModels>(settings), RecipeValue()};
  result.recipe = compile_recipe({text}, {(work / "model.ilike").string()}, RecipeValue::list(), result.models->host());
  return result;
}

// N(theta | 0, sd^2) N(1 | theta, 1) at theta = 0.5, where sd is a constant that only the C++ names
static double value(const Compiled &model, double sd)
{
  RecipeValue constants = RecipeValue::list();
  constants.push_back(sd, "sd");
  std::vector<std::string> told;
  const PreparedRecipe prepared = prepare_recipe(model.recipe, {}, constants, PreparationOptions(), told);
  model.models->tell(prepared);
  double sign = 0.0;
  return do_evaluate_log(prepared.recipe, prepared.constants, Parameters(), Parameters("theta", 0.5), {}, "", 1, sign);
}
static bool is_right(const Compiled &model, double sd)
{
  return std::abs(value(model, sd) - dnorm(0.5, 0.0, sd) - dnorm(1.0, 0.5, 1.0)) < 1e-12;
}

static std::chrono::steady_clock::time_point asked;

int main(int argc, char **argv)
{
  if (argc != 3)
  {
    std::cerr << "usage: run_compiler <model_compiler.txt> <a folder, which is emptied>" << std::endl;
    return 2;
  }
  work = fs::absolute(argv[2]);
  fs::remove_all(work);
  fs::create_directories(work);
  CompilerSettings settings = read_compiler_settings(argv[1]);
  settings.cache = (work / "models").string();
  settings.time_limit = 600.0;

  try
  {
    // several processes that want one model: it is built once
    for (int i = 0; i < 3; ++i)
      if (fork() == 0)
      {
        bool right = false;
        error_of([&]() { right = is_right(compiled(settings), 1.0); });
        _exit(right ? 0 : 1);
      }
    int status = 0;
    bool all = true;
    for (int i = 0; i < 3; ++i)
      all = (wait(&status) > 0) && WIFEXITED(status) && (WEXITSTATUS(status) == 0) && all;
    check(all && (files_of(settings.cache, ".so").size() == 1), "three processes that want one model at once all get it");

    const fs::path library = files_of(settings.cache, ".so").at(0);
    const auto built = fs::last_write_time(library);
    {
      const Compiled first = compiled(settings), second = compiled(settings);
      check(fs::last_write_time(library) == built, "a model that was built is found");
      check(is_right(first, 1.0) && is_right(second, 2.0) && is_right(first, 3.0), "it runs, told the constants of each run");
      // (a model has a table of constants of its own: were it ilike's, unloading the model would destroy that)
      check(static_cast<const Parameters &>(Parameters::run_constants()).vector_size() == 0, "and has them in a table of its own");
    }
#ifndef __APPLE__ // (macOS keeps a library that has variables of its own for each thread)
    void *const still = dlopen(library.c_str(), RTLD_NOW | RTLD_NOLOAD);
    check(still == NULL, "a model that nobody holds is unloaded");
#endif

    // a file that imports another, with constants of each; and functions in another language, which
    // here are C++ functions of this program
    {
      write(work / "inner.ilike", "constants { q = 0.5; integer n = 50 }\nmodel {\n  x ~ norm(0, 1)\n  transition x = linear_gaussian(matrix = cpp::A, covariance = cpp::Q)\n"
            "  factor obs = linear_gaussian(y, x, matrix = [[1]], covariance = [[1]])\n  time = ssm(i, 0, 4, t, 0, dt, 1, 1)\n}\nalgorithm filter { particles = n }\n"
            "cpp {\narma::mat A(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(parameters[\"a\"][0])); }\n"
            "arma::mat Q(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(parameters[\"q\"][0])); }\n}\n");
      const std::string outer = "import \"inner.ilike\" as inner\ndata { y = [0.5, 1, 0.2, -0.3, 0.8] }\nmodel {\n  a ~ unif(0, 1)\n  factor particles = pf(inner)\n  factor kalman = kf(inner)\n}\n";
      CompiledModels models(settings);
      const RecipeValue recipe = compile_recipe({outer}, {(work / "outer.ilike").string()}, RecipeValue::list(), models.host());
      const std::vector<std::string> factors = recipe["factor_names"].as_strings();
      // the mean of the particle filter's estimates, over the likelihood (by the Kalman filter)
      auto ratio = [&](const RecipeValue &constants, double &kalman) {
        std::vector<std::string> warnings;
        const PreparedRecipe prepared = prepare_recipe(recipe, {}, constants, PreparationOptions(), warnings);
        models.tell(prepared);
        auto value = [&](const std::string &factor, size_t seed) {
          double sign = 0.0;
          const int number = int(std::find(factors.begin(), factors.end(), factor) - factors.begin()) + 1;
          return do_evaluate_log(prepared.recipe, prepared.constants, Parameters(), Parameters("a", 0.7), {number}, "", seed, sign); };
        kalman = value("kalman", 1);
        double total = 0.0;
        for (size_t seed = 1; seed <= 400; ++seed)
          total += std::exp(value("particles", seed) - kalman) / 400.0;
        return total; };
      double usual = 0.0, wider = 0.0;
      check(std::abs(ratio(RecipeValue::list(), usual) - 1.0) < 0.05, "a file that imports another: the particle filter's estimates average to the likelihood");
      RecipeValue inner = RecipeValue::list(), constants = RecipeValue::list();
      inner.push_back(4.0, "q");
      constants.push_back(inner, "inner");
      check((std::abs(ratio(constants, wider) - 1.0) < 0.05) && (std::abs(wider - usual) > 0.5), "and so with another value of the imported file's constant");
      const std::string missing = error_of([&]() { compile_recipe({"import \"none.ilike\" as n\nmodel { a ~ norm(0, 1)\n factor f = pf(n, 10) }\n"}, {(work / "outer.ilike").string()}, RecipeValue::list(), models.host()); });
      check(missing.find("the imported file none.ilike was not found (looked for " + (work / "none.ilike").string() + ").") != std::string::npos, "an imported file that is not there is named");
    }
    {
      CompiledModels models(settings);
      const std::string text = "constants { s = 2 }\ndata { y = [1, 3] }\nmodel {\n  theta ~ norm(0, 1)\n  factor l = py::loss(theta, y, s)\n}\npy {\ndef loss(theta, y, s): return -s*theta*sum(y)\n}\n";
      const std::string names = (work / "python.ilike").string();
      const std::string refused = error_of([&]() { compile_recipe({text}, {names}, RecipeValue::list(), models.host()); });
      check(refused.find("functions in R, Python or Julia cannot be called from here.") != std::string::npos, "a program that cannot call Python says so");
      std::string loaded;
      CompileHost host;
      models.foreign = [](void *context, int, const ForeignArgument *arguments, int, Parameters &results) {
        const double theta = (*static_cast<const arma::mat *>(arguments[0].value))(0), sum = arma::accu(*static_cast<const arma::mat *>(arguments[1].value));
        results[""] = arma::mat(1, 1, arma::fill::value(-*static_cast<double *>(context) * theta * sum)); };
      models.foreign_context = [](const RecipeValue &functions) { // (the constant's value is in the text of the call)
        const std::string call = functions[0]["expression"].as_string();
        return std::shared_ptr<void>(new double(std::atof(call.substr(call.rfind(',') + 1).c_str())), [](void *p) { delete static_cast<double *>(p); }); };
      host = models.host();
      host.load_code = [&loaded](const std::string &language, const std::string &, const std::string &code, bool) { loaded = language + ":" + code.substr(0, code.find('(')); };
      host.with_values = [](const std::string &, const std::string &expression, const std::vector<std::string> &used, const RecipeValue &constants) {
        return expression.substr(0, expression.rfind(used[0])) + number_text(constants[used[0]].as_double()) + ")"; };
      RecipeValue recipe = compile_recipe({text}, {names}, RecipeValue::list(), host);
      const std::vector<std::string> factors = recipe["factor_names"].as_strings();
      const int loss = int(std::find(factors.begin(), factors.end(), "l") - factors.begin()) + 1;
      auto at = [&](double s) {
        RecipeValue constants = RecipeValue::list();
        constants.push_back(s, "s");
        std::vector<std::string> warnings;
        PreparedRecipe prepared = prepare_recipe(recipe, {}, constants, PreparationOptions(), warnings);
        if (!prepared.compile_again.empty())
        {
          recipe = compile_again(recipe, prepared.given, prepared.compile_again, host);
          prepared = prepare_recipe(recipe, {}, constants, PreparationOptions(), warnings);
        }
        double sign = 0.0;
        return do_evaluate_log(prepared.recipe, prepared.constants, Parameters(), Parameters("theta", 0.5), {loss}, "", 1, sign); };
      check((loaded.find("py:") == 0) && (loaded.find("def loss") != std::string::npos) && (at(2.0) == -4.0), "a function in another language is loaded and called by the program");
      check((at(3.0) == -6.0) && (at(3.0) == -6.0), "a constant in such a call is given another value by compiling again");
      const RecipeValue described = describe_model({text + "algorithm one { importance_points = 10 }\nalgorithm two { move m = metropolis(norm_rw(theta, 1)) }\n"}, {names});
      check((described["sections"].size() == 2) && (described["sections"][0]["name"].as_string() == "one") && (described["sections"][0]["entry"].as_string() == "IS") &&
                (described["sections"][1]["entry"].as_string() == "MCMC") && (described["constants"][0]["name"].as_string() == "s") &&
                (described["constants"][0]["value"].as_double() == 2.0) && (described["variables"].as_strings() == std::vector<std::string>({"theta"})) &&
                (described["languages"].as_strings() == std::vector<std::string>({"py"})), "a file is described without compiling it");
    }
    std::vector<fs::path> before = files_of(settings.cache, ".so");

    // what is built anew
    // (in another process: one that has had the library loaded may still have it)
    fs::remove(library);
    write(library, "not a library");
    if (fork() == 0)
    {
      bool right = false;
      error_of([&]() { right = is_right(compiled(settings), 1.0); });
      _exit(right ? 0 : 1);
    }
    check((wait(&status) > 0) && WIFEXITED(status) && (WEXITSTATUS(status) == 0) && (fs::file_size(library) > 1000), "a damaged model is built again");
    write(work / "mine.h", "inline double shift() { return 1.0; }\n");
    const std::string uses_header = "#include \"mine.h\"\ndouble shifted() { return shift(); }";
    compiled(settings, uses_header);
    write(work / "mine.h", "inline double shift() { return 2.0; }\n");
    compiled(settings, uses_header);
    check(files_of(settings.cache, ".so").size() == before.size() + 2, "so is one whose author changed a header of their own");

    // what fails
    std::string message = error_of([&]() { compiled(settings, "double g() { return not_there; }"); });
    check((message.find("The model's C++ does not compile. The compiler says:\n") == 0) && (message.find("not_there") != std::string::npos), "the compiler's errors are given");
    {
      const Compiled stops = compiled(settings, "struct Stops { Stops(const Parameters &p) { if (p[\"theta\"][0] > 0.0) ilike::stop(\"stopped by the model\"); } };\n"
                                                "#define dnorm(x, m, s) (Stops(parameters), ilike::dnorm(x, m, s))");
      message = error_of([&]() { value(stops, 1.0); });
      check(message.find("stopped by the model") != std::string::npos, "an error that a model's own C++ raises arrives with its text");
    }
    CompilerSettings other = settings;
    other.compiler = (work / "no_compiler").string();
    message = error_of([&]() { compiled(other); });
    check(message.find("cannot be started") != std::string::npos, "a compiler that is not there: " + message);
    write(work / "a_file", "");
    other = settings;
    other.cache = (work / "a_file").string();
    message = error_of([&]() { compiled(other); });
    check(message.find("cannot be written to") != std::string::npos, "a folder that cannot be written to is named");

    // a compiler that never ends, which has started another program
    other = settings;
    other.compiler = (work / "hangs").string();
    write(other.compiler, "#!/bin/sh\nsleep 1000 &\necho $! > '" + (work / "child").string() + "'\nsleep 1000\n");
    fs::permissions(other.compiler, fs::perms::owner_all);
    other.time_limit = 0.5;
    auto child_has_ended = []() {
      std::ifstream in(work / "child");
      pid_t child = 0;
      in >> child;
      for (int i = 0; (i < 200) && (kill(child, 0) == 0); ++i)
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
      return (child > 0) && (kill(child, 0) != 0);
    };
    asked = std::chrono::steady_clock::now();
    message = error_of([&]() { compiled(other); });
    check((message == "The C++ compiler had not finished after 0.5 seconds, and was stopped.") && (seconds_since(asked) < 5.0), "a compiler that hangs is stopped at the time limit");
    check(child_has_ended(), "and so is what it started");

    // the user's interrupt (which is no std::exception: see hooks.h)
    fs::remove(work / "child");
    other.time_limit = 0.0;
    ilike_main_thread() = std::this_thread::get_id();
    install_hooks({[](const std::string &text) { throw std::runtime_error(text); }, [](const std::string &) {}, [](const std::string &) {},
                   []() { if (seconds_since(asked) > 0.5) throw 1; }, [](double, const std::string &) {}, [](double, const std::string &) {}, []() {}});
    asked = std::chrono::steady_clock::now();
    bool interrupted = false;
    try
    {
      compiled(other);
    }
    catch (int)
    {
      interrupted = true;
    }
    check(interrupted && child_has_ended(), "an interrupt ends the compiler and what it started");
  }
  catch (const std::exception &error)
  {
    check(false, std::string("stopped by an error: ") + error.what());
  }
  std::cout << (failures == 0 ? "All passed." : std::to_string(failures) + " failed.") << std::endl;
  return failures == 0 ? 0 : 1;
}
