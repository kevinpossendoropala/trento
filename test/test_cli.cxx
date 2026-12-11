// Command-line tests: the trento program run in a scratch directory, as a user
// runs it. TRENTO_EXE is set by test/CMakeLists.txt. Known issues of the command
// line are at the end, tagged [known_issue].

#include <sys/wait.h>

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <boost/filesystem/fstream.hpp>

#include "catch.hpp"
#include "util.h"

namespace {

struct Result {
  int status;       // exit status; 128 + signal if killed; 124 after the time limit
  std::string out;  // standard output
  std::string err;  // standard error
};

std::string slurp(const fs::path& path) {
  fs::ifstream ifs{path};
  std::stringstream buffer;
  buffer << ifs.rdbuf();
  return buffer.str();
}

// Run trento with `args` in `dir`, stopping it after `seconds`.
Result run(const fs::path& dir, const std::string& args, int seconds = 60) {
  fs::create_directories(dir);
  const auto out = dir / "stdout.txt";
  const auto err = dir / "stderr.txt";
  const std::string command =
    "cd '" + dir.string() + "' && timeout " + std::to_string(seconds) + " " +
    TRENTO_EXE + " " + args + " > '" + out.string() + "' 2> '" + err.string() + "'";
  const int raw = std::system(command.c_str());
  int status = -1;
  if (WIFEXITED(raw))
    status = WEXITSTATUS(raw);
  else if (WIFSIGNALED(raw))
    status = 128 + WTERMSIG(raw);
  return Result{status, slurp(out), slurp(err)};
}

std::vector<double> fields(const std::string& line) {
  std::istringstream stream{line};
  std::vector<double> values;
  double x;
  while (stream >> x)
    values.push_back(x);
  return values;
}

// A clean refusal: the program ran to its own end with a nonzero status, without
// a signal, an abort or the time limit.
bool refused(const Result& r) {
  return r.status > 0 && r.status < 124;
}

}  // unnamed namespace

TEST_CASE( "help lists every option" ) {
  temporary_path temp{};
  auto r = run(temp.path, "--help");
  CHECK( r.status == 0 );
  for (const auto* option : {
         "--entropy-dict-dir", "--output", "--sparse-output", "--output-format",
         "--reduced-thickness-form", "--fluctuation-type", "--nucleon-width-probability",
         "--number-nucleons", "--woods-saxon-radius", "--woods-saxon-thickness",
         "--woods-saxon-omega", "--beta2", "--beta3", "--beta4", "--centrality-min",
         "--centrality-max", "--random-seed", "--ncoll"}) {
    INFO( option );
    CHECK( r.out.find(option) != std::string::npos );
  }
}

TEST_CASE( "the same seed gives the same events" ) {
  temporary_path temp{};
  auto a = run(temp.path / "a", "Pb Pb 5 --random-seed 31 --grid-max 8");
  auto b = run(temp.path / "b", "Pb Pb 5 --random-seed 31 --grid-max 8");
  auto c = run(temp.path / "c", "Pb Pb 5 --random-seed 32 --grid-max 8");
  REQUIRE( a.status == 0 );
  CHECK( event_lines(a.out).size() == 5 );
  CHECK( event_lines(a.out) == event_lines(b.out) );
  CHECK( event_lines(a.out) != event_lines(c.out) );
}

TEST_CASE( "text output on the command line" ) {
  temporary_path temp{};
  auto r = run(temp.path, "Au Au 3 --random-seed 4 --output events -q");
  REQUIRE( r.status == 0 );
  for (const auto* name : {"0.dat", "1.dat", "2.dat"}) {
    INFO( name );
    auto text = slurp(temp.path / "events" / name);
    CHECK( text.substr(0, 9) == "# event " + std::string{name}.substr(0, 1) );
  }

  auto h = run(temp.path, "Au Au 1 --random-seed 4 --output plain --no-header -q");
  REQUIRE( h.status == 0 );
  auto text = slurp(temp.path / "plain" / "0.dat");
  REQUIRE( !text.empty() );
  CHECK( text[0] != '#' );
}

TEST_CASE( "sparse output on the command line" ) {
  temporary_path temp{};
  auto r = run(temp.path, "Pb Pb 2 --random-seed 5 --output events -S -q");
  REQUIRE( r.status == 0 );
  for (auto n : {0, 1})
    for (const auto* kind : {"TA", "TB", "ic"}) {
      auto name = std::string{kind} + std::to_string(n) + ".dat";
      INFO( name );
      CHECK( fs::exists(temp.path / "events" / name) );
    }
}

TEST_CASE( "binary collisions on the command line" ) {
  // The event line gains an ncoll column, and ncoll_list<n>.dat has one line per
  // binary collision.
  temporary_path temp{};
  auto r = run(temp.path, "p Pb 4 --random-seed 6 --ncoll --output events");
  REQUIRE( r.status == 0 );
  auto lines = event_lines(r.out);
  REQUIRE( lines.size() == 4 );
  for (std::size_t n = 0; n < lines.size(); ++n) {
    INFO( lines[n] );
    auto values = fields(lines[n]);
    REQUIRE( values.size() == 9 );
    std::ifstream list{(temp.path / "events" / ("ncoll_list" + std::to_string(n) + ".dat")).string()};
    int count = 0;
    std::string line;
    while (std::getline(list, line))
      ++count;
    CHECK( count == static_cast<int>(values[3]) );
  }
}

TEST_CASE( "a configuration file is read like the command line" ) {
  temporary_path temp{};
  fs::create_directories(temp.path);
  {
    fs::ofstream cfg{temp.path / "trento.cfg"};
    cfg << "projectile = Au\nprojectile = Au\nnumber-events = 3\n"
        << "reduced-thickness = 0.5\nfluctuation = 0.8\nnucleon-width = 0.6\n"
        << "cross-section = 4.2\ngrid-max = 8\ngrid-step = 0.25\nrandom-seed = 9\n";
  }
  auto from_file = run(temp.path / "file", "-c ../trento.cfg");
  auto from_args = run(temp.path / "args",
    "Au Au 3 -p 0.5 -k 0.8 -w 0.6 -x 4.2 --grid-max 8 --grid-step 0.25 --random-seed 9");
  REQUIRE( from_file.status == 0 );
  CHECK( event_lines(from_file.out).size() == 3 );
  CHECK( event_lines(from_file.out) == event_lines(from_args.out) );
}

TEST_CASE( "a fixed impact parameter" ) {
  temporary_path temp{};
  auto r = run(temp.path, "Pb Pb 4 --random-seed 7 --b-min 3.5 --b-max 3.5");
  REQUIRE( r.status == 0 );
  auto lines = event_lines(r.out);
  REQUIRE( lines.size() == 4 );
  for (const auto& line : lines)
    CHECK( fields(line)[1] == Approx(3.5) );
}

TEST_CASE( "an unknown projectile is refused" ) {
  temporary_path temp{};
  auto r = run(temp.path, "Pb Xx 1");
  CHECK( refused(r) );
  CHECK( r.err.find("Xx") != std::string::npos );
}

TEST_CASE( "centrality selection on the command line" ) {
  // b-min/b-max are ignored when a centrality range is given.
  temporary_path temp{};
  fs::create_directories(temp.path);
  { fs::ofstream{temp.path / "dict.dat"} << "0\t5\t1000000\t60\n"; }
  auto r = run(temp.path,
    "Pb Pb 3 --random-seed 8 --entropy-dict-dir dict.dat --centrality-min 0 "
    "--centrality-max 5 --b-min 14 --b-max 15");
  REQUIRE( r.status == 0 );
  auto lines = event_lines(r.out);
  REQUIRE( lines.size() == 3 );
  for (const auto& line : lines) {
    INFO( line );
    CHECK( fields(line)[3] > 60. );
  }
}

// ---------------------------------------------------------------------------
// Known issues of the command line.

TEST_CASE( "quiet prints nothing", "[known_issue]" ) {
  // -q: "do not print event properties to stdout". This fork still prints the
  // impact-parameter range, " run events " and each event's multiplicity.
  temporary_path temp{};
  auto r = run(temp.path, "Pb Pb 2 --random-seed 1 -q");
  REQUIRE( r.status == 0 );
  CHECK( r.out.empty() );
}

TEST_CASE( "o is the short form of output", "[known_issue]" ) {
  // Upstream: -o is --output. This fork also gave -o to --entropy-dict-dir, so
  // "-o DIR" stops with "option '-o' is ambiguous".
  temporary_path temp{};
  auto r = run(temp.path, "p p 1 --random-seed 2 -o events -q");
  CHECK( r.status == 0 );
  CHECK( fs::exists(temp.path / "events" / "0.dat") );
}

TEST_CASE( "centrality without a dictionary is refused", "[known_issue]" ) {
  // --centrality-min/max without --entropy-dict-dir: fopen gives a null pointer
  // and fscanf crashes (segmentation fault).
  temporary_path temp{};
  auto r = run(temp.path, "Pb Pb 1 --centrality-min 0 --centrality-max 10");
  CHECK( refused(r) );
}

TEST_CASE( "a centrality not in the dictionary is refused", "[known_issue]" ) {
  // The dictionary is read until both centralities are found as exact values; a
  // value that is not in the file (or the default -1 of --centrality-max) makes
  // the loop read past the end forever.
  temporary_path temp{};
  fs::create_directories(temp.path);
  { fs::ofstream{temp.path / "dict.dat"} << "0\t5\t1000000\t60\n"; }
  auto r = run(temp.path,
    "Pb Pb 1 --entropy-dict-dir dict.dat --centrality-min 0 --centrality-max 7.5", 20);
  CHECK( refused(r) );
}

TEST_CASE( "Deformed without a nucleon number is refused", "[known_issue]" ) {
  // -A defaults to 0: a "Deformed" nucleus without nucleons never collides, and
  // the impact-parameter loop runs forever.
  temporary_path temp{};
  auto r = run(temp.path, "Deformed Deformed 1 -R 5 -a 0.5", 20);
  CHECK( refused(r) );
}

TEST_CASE( "collision lists stay out of the working directory", "[known_issue]" ) {
  // --ncoll without --output writes ncoll_list<n>.dat into the current directory.
  temporary_path temp{};
  auto r = run(temp.path, "p p 2 --random-seed 3 --ncoll -q");
  REQUIRE( r.status == 0 );
  CHECK( !fs::exists(temp.path / "ncoll_list0.dat") );
}

TEST_CASE( "an output directory with .h in its name gets the events", "[known_issue]" ) {
  // Output::Output takes any output path that contains ".h" for an HDF5 file name
  // and skips the text files; "out.hires" has no HDF5 extension either, so nothing
  // is written and the run ends normally.
  temporary_path temp{};
  auto r = run(temp.path, "p p 1 --random-seed 2 --output out.hires -q");
  REQUIRE( r.status == 0 );
  CHECK( fs::exists(temp.path / "out.hires" / "0.dat") );
}

TEST_CASE( "output-format without output names the missing option", "[known_issue]" ) {
  // Today nothing is written and the run ends normally (before main was merged:
  // "boost::bad_any_cast: failed conversion using boost::any_cast").
  temporary_path temp{};
  auto r = run(temp.path, "p p 1 --output-format");
  CHECK( refused(r) );
  CHECK( r.err.find("output") != std::string::npos );
}
