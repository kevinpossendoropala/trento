// Tests of what this fork added to TRENTo: sparse TA/TB/ic files, output-format,
// the list of binary collisions, the "Deformed" species, the fluctuation
// distributions, the "Linear" reduced thickness, and centrality selection.
// Every check is exact or at the round-off of the printed numbers.

#include <cmath>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <boost/filesystem/fstream.hpp>

#include "catch.hpp"
#include "util.h"

#include "../src/collider.h"
#include "../src/event.h"
#include "../src/nucleon.h"
#include "../src/nucleus.h"
#include "../src/output.h"
#include "../src/random.h"

using namespace trento;

namespace {

// The options Event and NucleonCommon read, with values for a small grid.
VarMap event_var_map(std::map<std::string, boost::any>&& changes = {}) {
  std::map<std::string, boost::any> args{
    {"ncoll", false},
    {"normalization", 1.7},
    {"reduced-thickness", 0.},
    {"grid-max", 9.},
    {"grid-step", 0.3},
    {"fluctuation", 1.},
    {"cross-section", 6.4},
    {"nucleon-width", 0.5},
    {"constit-width", 0.5},
    {"constit-number", 1},
  };
  for (auto&& c : changes)
    args[c.first] = c.second;
  return make_var_map(std::move(args));
}

// A Pb+Pb event at impact parameter b.
void pbpb_event(Event& event, const NucleonCommon& nc, double b) {
  auto nucleusA = Nucleus::create("Pb");
  auto nucleusB = Nucleus::create("Pb");
  nucleusA->sample_nucleons(+.5*b);
  nucleusB->sample_nucleons(-.5*b);
  for (auto&& A : *nucleusA)
    for (auto&& B : *nucleusB)
      nc.participate(A, B);
  event.compute(*nucleusA, *nucleusB, nc);
}

// The options Collider reads.
VarMap collider_var_map(std::map<std::string, boost::any>&& changes) {
  std::map<std::string, boost::any> args{
    {"number-events", 3},
    {"quiet", false},
    {"no-header", false},
    {"ncoll", false},
    {"random-seed", static_cast<int64_t>(-1)},
    {"projectile", std::vector<std::string>{"Pb", "Pb"}},
    {"b-min", 0.},
    {"b-max", -1.},
    {"normalization", 1.},
    {"reduced-thickness", 0.},
    {"grid-max", 9.},
    {"grid-step", 0.3},
    {"fluctuation", 1.},
    {"cross-section", 6.4},
    {"nucleon-width", 0.5},
    {"constit-width", 0.5},
    {"constit-number", 1},
    {"nucleon-min-dist", 0.},
  };
  for (auto&& c : changes)
    args[c.first] = c.second;
  return make_var_map(std::move(args));
}

std::vector<std::vector<double>> read_rows(const fs::path& path) {
  std::vector<std::vector<double>> rows;
  fs::ifstream ifs{path};
  std::string line;
  while (std::getline(ifs, line)) {
    std::istringstream fields{line};
    std::vector<double> row;
    double x;
    while (fields >> x)
      row.push_back(x);
    rows.push_back(row);
  }
  return rows;
}

std::vector<double> fields(const std::string& line) {
  std::istringstream stream{line};
  std::vector<double> values;
  double x;
  while (stream >> x)
    values.push_back(x);
  return values;
}

}  // unnamed namespace

TEST_CASE( "sparse output" ) {
  // Each event gives TA<n>.dat, TB<n>.dat and ic<n>.dat: a header line
  // "event step multiplicity xmin ymin", then one line per positive cell,
  // "y x value", with the coordinates of the cell's lower corner (the format
  // ICCING reads, src/io.cpp ReadSparseGrid).
  auto var_map = event_var_map();
  Event event{var_map};
  NucleonCommon nc{var_map};
  pbpb_event(event, nc, 4.);

  temporary_path temp{};
  Output output{make_var_map({
    {"quiet", true},
    {"number-events", 10},
    {"no-header", false},
    {"output", temp.path},
    {"sparse-output", true},
  })};
  output(7, 4., 0, event);

  const auto step = event.dxy_;
  const auto xymax = .5*event.nsteps_*step;

  const std::map<std::string, const Event::Grid*> grids{
    {"TA", &event.TA_thickness_grid()},
    {"TB", &event.TB_thickness_grid()},
    {"ic", &event.reduced_thickness_grid()},
  };
  for (const auto& g : grids) {
    INFO( "file " << g.first << "7.dat" );
    const auto& grid = *g.second;
    auto rows = read_rows(temp.path / (g.first + "7.dat"));
    REQUIRE( rows.size() > 1 );

    // header
    REQUIRE( rows.front().size() == 5 );
    CHECK( rows.front()[0] == 7 );
    CHECK( rows.front()[1] == Approx(step) );
    CHECK( rows.front()[2] == Approx(event.multiplicity()).epsilon(1e-5) );
    CHECK( rows.front()[3] == Approx(-xymax) );
    CHECK( rows.front()[4] == Approx(-xymax) );

    // every positive cell once, with its value at the printed precision
    std::size_t positive = 0;
    for (auto iy = 0; iy < event.nsteps_; ++iy)
      for (auto ix = 0; ix < event.nsteps_; ++ix)
        if (grid[iy][ix] > 0.)
          ++positive;
    CHECK( rows.size() - 1 == positive );

    bool all_correct = true;
    for (std::size_t n = 1; n < rows.size(); ++n) {
      const auto& row = rows[n];
      REQUIRE( row.size() == 3 );
      auto iy = static_cast<int>(std::lround((row[0] + xymax)/step));
      auto ix = static_cast<int>(std::lround((row[1] + xymax)/step));
      REQUIRE( iy >= 0 );
      REQUIRE( ix >= 0 );
      REQUIRE( iy < event.nsteps_ );
      REQUIRE( ix < event.nsteps_ );
      all_correct = all_correct
        && row[0] == Approx(iy*step - xymax).margin(1e-4)
        && row[1] == Approx(ix*step - xymax).margin(1e-4)
        && row[2] == Approx(grid[iy][ix]).epsilon(1e-5);
    }
    CHECK( all_correct );
  }
}

TEST_CASE( "output-format adds an HDF5 file to the text files" ) {
  // --output DIR --output-format: the block-grid text file of each event in DIR,
  // as with --output DIR alone, and the events in DIR.hdf5 too.
  auto var_map = event_var_map();
  Event event{var_map};
  NucleonCommon nc{var_map};
  pbpb_event(event, nc, 3.);

  temporary_path temp{};
  const auto dir = temp.path / "events";
  fs::create_directories(temp.path);  // DIR.hdf5 is created in DIR's parent
#ifdef TRENTO_HDF5
  Output output{make_var_map({
    {"quiet", true},
    {"number-events", 5},
    {"no-header", true},
    {"output", dir},
    {"output-format", true},
  })};
  output(2, 3., 0, event);
  CHECK( fs::exists(temp.path / "events.hdf5") );
#else
  // Without HDF5 the option is refused.
  CHECK_THROWS_AS( Output(make_var_map({
    {"quiet", true},
    {"number-events", 5},
    {"no-header", true},
    {"output", dir},
    {"output-format", true},
  })), std::runtime_error );
  Output output{make_var_map({
    {"quiet", true},
    {"number-events", 5},
    {"no-header", true},
    {"output", dir},
  })};
  output(2, 3., 0, event);
#endif

  auto rows = read_rows(dir / "2.dat");
  REQUIRE( static_cast<int>(rows.size()) == event.nsteps_ );
  const auto& grid = event.reduced_thickness_grid();
  bool all_correct = true;
  for (auto iy = 0; iy < event.nsteps_; ++iy) {
    REQUIRE( static_cast<int>(rows[iy].size()) == event.nsteps_ );
    for (auto ix = 0; ix < event.nsteps_; ++ix)
      all_correct = all_correct && rows[iy][ix] == Approx(grid[iy][ix]).epsilon(1e-5);
  }
  CHECK( all_correct );
}

TEST_CASE( "binary collision list of p+p" ) {
  // One collision per event, at the midpoint of the two protons: the origin.
  constexpr auto N = 10;
  temporary_path temp{};
  {
    capture_stdout capture;
    Collider collider{collider_var_map({
      {"number-events", N},
      {"quiet", true},
      {"ncoll", true},
      {"projectile", std::vector<std::string>{"p", "p"}},
      {"grid-max", 3.},
      {"grid-step", 0.2},
      {"output", temp.path},
    })};
    collider.run_events();
  }

  for (auto n = 0; n < N; ++n) {
    INFO( "event " << n );
    auto rows = read_rows(temp.path / ("ncoll_list" + std::to_string(n) + ".dat"));
    REQUIRE( rows.size() == 1 );
    REQUIRE( rows[0].size() == 2 );
    CHECK( rows[0][0] == 0. );
    CHECK( rows[0][1] == 0. );
  }
}

TEST_CASE( "binary collision list of Pb+Pb" ) {
  // As many lines as binary collisions, each inside the grid.
  constexpr auto N = 3;
  temporary_path temp{};
  std::vector<std::string> lines;
  {
    capture_stdout capture;
    Collider collider{collider_var_map({
      {"number-events", N},
      {"ncoll", true},
      {"output", temp.path},
    })};
    collider.run_events();
    lines = event_lines(capture.stream.str());
  }

  REQUIRE( lines.size() == N );
  for (auto n = 0; n < N; ++n) {
    INFO( "event " << n << ": " << lines[n] );
    auto values = fields(lines[n]);
    REQUIRE( values.size() == 9 );  // event b npart ncoll mult e2 e3 e4 e5
    auto ncoll = static_cast<std::size_t>(values[3]);
    auto rows = read_rows(temp.path / ("ncoll_list" + std::to_string(n) + ".dat"));
    CHECK( rows.size() == ncoll );
    for (const auto& row : rows) {
      REQUIRE( row.size() == 2 );
      CHECK( std::fabs(row[0]) < 20. );
      CHECK( std::fabs(row[1]) < 20. );
    }
  }
}

TEST_CASE( "Deformed species" ) {
  // "Deformed" builds a deformed Woods-Saxon nucleus from the -A, -R, -a, -W,
  // --beta2/3/4 options.
  std::size_t A = 50;
  double R = 4., a = .5, beta2 = .2, beta3 = -.1, beta4 = .05;
  auto nucleus = Nucleus::create("Deformed", 0., A, R, a, 0., beta2, beta3, beta4);

  std::size_t count = 0;
  for (const auto& nucleon : *nucleus) {
    (void)nucleon;
    ++count;
  }
  CHECK( count == A );

  // radius = R (1 + .63|beta2| + .75|beta3| + .85|beta4|) + 3a
  CHECK( nucleus->radius() ==
         Approx(R*(1. + .63*.2 + .75*.1 + .85*.05) + 3.*a) );

  // The built-in deformed species keep upstream's parameters: their radius is
  // R (1 + .63|beta2| + .85|beta4|) + 3a, as before beta3 was added.
  CHECK( Nucleus::create("U")->radius() ==
         Approx(6.81*(1. + .63*.280 + .85*.093) + 3.*.600) );
  CHECK( Nucleus::create("Au2")->radius() ==
         Approx(6.38*(1. + .63*.131 + .85*.031) + 3.*.535) );

  // Nucleons are sampled inside the maximum radius.
  nucleus->sample_nucleons(0.);
  for (const auto& nucleon : *nucleus) {
    auto r = std::sqrt(nucleon.x()*nucleon.x() + nucleon.y()*nucleon.y() +
                       nucleon.z()*nucleon.z());
    CHECK( r <= nucleus->radius() + 7.*a );
  }
}

TEST_CASE( "fluctuation distributions" ) {
  // Gamma: the standard gamma distribution with shape k and scale 1/k (unit mean),
  // as upstream. LogNormal: the standard log-normal with m = 0 and s = k.
  for (auto k : {0.3, 1., 2.5}) {
    INFO( "k = " << k );
    random::Engine e1{12345}, e2{12345};

    random::DistributionWrapper gamma{"Gamma", k};
    std::gamma_distribution<double> gamma_ref{k, 1./k};
    bool gamma_same = true;
    for (int n = 0; n < 200; ++n)
      gamma_same = gamma_same && gamma(e1) == gamma_ref(e2);
    CHECK( gamma_same );

    random::DistributionWrapper lognormal{"LogNormal", k};
    std::lognormal_distribution<double> lognormal_ref{0., k};
    bool lognormal_same = true;
    for (int n = 0; n < 200; ++n)
      lognormal_same = lognormal_same && lognormal(e1) == lognormal_ref(e2);
    CHECK( lognormal_same );
  }
}

TEST_CASE( "Linear reduced thickness" ) {
  // -F Linear: T_R = norm (T_A T_B)^(3/4) in every cell.
  auto var_map = event_var_map({{"reduced-thickness-form", std::string{"Linear"}}});
  Event event{var_map};
  NucleonCommon nc{var_map};
  pbpb_event(event, nc, 5.);

  const auto& TA = event.TA_thickness_grid();
  const auto& TB = event.TB_thickness_grid();
  const auto& TR = event.reduced_thickness_grid();
  bool all_correct = true;
  double total = 0.;
  for (auto iy = 0; iy < event.nsteps_; ++iy)
    for (auto ix = 0; ix < event.nsteps_; ++ix) {
      auto expected = 1.7*std::pow(TA[iy][ix]*TB[iy][ix], 3./4.);
      all_correct = all_correct && TR[iy][ix] == Approx(expected).epsilon(1e-12);
      total += TR[iy][ix];
    }
  CHECK( all_correct );
  CHECK( total > 0. );
}

TEST_CASE( "centrality selection" ) {
  // With --centrality-min/max the events are drawn until their multiplicity lies
  // between the dictionary's entropies for the two centralities, times the
  // normalization. Dictionary lines: "c1 c2 S(c1) S(c2)".
  temporary_path temp{};
  fs::create_directories(temp.path);
  auto dictionary = temp.path / "dictionary.dat";
  {
    fs::ofstream ofs{dictionary};
    ofs << "0\t10\t1000000\t20\n"
        << "10\t20\t20\t10\n";
  }

  for (auto norm : {1., 2.}) {
    INFO( "normalization " << norm );
    constexpr auto N = 4;
    std::vector<std::string> lines;
    {
      capture_stdout capture;
      Collider collider{collider_var_map({
        {"number-events", N},
        {"normalization", norm},
        {"centrality-min", 0.},
        {"centrality-max", 10.},
        {"entropy-dict-dir", dictionary},
      })};
      collider.run_events();
      lines = event_lines(capture.stream.str());
    }

    REQUIRE( lines.size() == N );
    for (auto n = 0; n < N; ++n) {
      INFO( lines[n] );
      auto values = fields(lines[n]);
      CHECK( values[0] == n );
      CHECK( values[3] > 20.*norm );
      CHECK( values[3] < 1e6*norm );
    }
  }
}
