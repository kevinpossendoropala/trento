// The test program's main: Catch's own, after seeding TRENTo's random engine.
//
// The engine is seeded from the hardware by default, so without this two runs of
// the statistical tests would see different events. The seed is fixed for
// repeatable runs; set TRENTO_TEST_SEED to try another one.
#define CATCH_CONFIG_RUNNER
#include "catch.hpp"

#include <cstdlib>
#include <string>

#include "../src/random.h"

int main(int argc, char* argv[]) {
  unsigned long long seed = 20261211;
  if (const char* env = std::getenv("TRENTO_TEST_SEED"))
    seed = std::stoull(env);
  trento::random::engine.seed(static_cast<trento::random::Engine::result_type>(seed));
  return Catch::Session().run(argc, argv);
}
