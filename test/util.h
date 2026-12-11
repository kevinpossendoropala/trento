// TRENTO: Reduced Thickness Event-by-event Nuclear Topology
// Copyright 2015 Jonah E. Bernhard, J. Scott Moreland
// MIT License

#ifndef UTIL_H
#define UTIL_H

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <boost/filesystem.hpp>
#include <boost/program_options/variables_map.hpp>

#include "../src/fwd_decl.h"

// testing utilities

// Factory function; create a dummy boost::program_options::variables_map.
// Options this fork added and the arguments leave out get the defaults of the
// command line (src/trento.cxx), so the upstream tests run unchanged.
VarMap make_var_map(std::map<std::string, boost::any>&& args);

// The lines of the program's standard output that describe an event: they start
// with the event number and have at least eight fields. This fork also prints other
// lines (the impact-parameter range, " run events ", each multiplicity).
std::vector<std::string> event_lines(const std::string& output);

// redirect stdout to a stringstream and safely restore upon destruction
struct capture_stdout {
  capture_stdout() {
    // replace stdout buffer
    cout_orig = std::cout.rdbuf(stream.rdbuf());
  }

  ~capture_stdout() {
    // restore stdout to working state
    std::cout.rdbuf(cout_orig);
  }

  std::streambuf* cout_orig;
  std::stringstream stream;
};

// path that deletes itself when it goes out of scope
struct temporary_path {
  temporary_path(const fs::path& ext = fs::path{})
      : path(
          fs::temp_directory_path() /
          fs::unique_path().replace_extension(ext)
        )
    {}
  ~temporary_path() {
    fs::remove_all(path);
  }
  const fs::path path;
};

#endif  // UTIL_H
