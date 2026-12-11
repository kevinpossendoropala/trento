// TRENTO: Reduced Thickness Event-by-event Nuclear Topology
// Copyright 2015 Jonah E. Bernhard, J. Scott Moreland
// MIT License

#include "util.h"

#include <iterator>

VarMap make_var_map(std::map<std::string, boost::any>&& args) {
  VarMap var_map{};
  for (auto&& a : args)
    var_map.emplace(a.first, po::variable_value{a.second, false});

  // Defaults of the options this fork added, as in src/trento.cxx.
  const std::map<std::string, boost::any> fork_defaults{
    {"reduced-thickness-form", std::string{"Default"}},
    {"fluctuation-type", std::string{"Gamma"}},
    {"nucleon-width-probability", 0.},
    {"number-nucleons", std::size_t{0}},
    {"woods-saxon-radius", 0.},
    {"woods-saxon-thickness", 0.},
    {"woods-saxon-omega", 0.},
    {"beta2", 0.},
    {"beta3", 0.},
    {"beta4", 0.},
    {"centrality-min", -1.},
    {"centrality-max", -1.},
    {"sparse-output", false},
    {"output-format", false},
  };
  for (const auto& d : fork_defaults)
    if (!var_map.count(d.first))
      var_map.emplace(d.first, po::variable_value{d.second, true});
  return var_map;
}

std::vector<std::string> event_lines(const std::string& output) {
  std::vector<std::string> lines;
  std::istringstream stream{output};
  std::string line;
  while (std::getline(stream, line)) {
    std::istringstream fields{line};
    std::vector<std::string> words{std::istream_iterator<std::string>{fields},
                                   std::istream_iterator<std::string>{}};
    if (words.size() < 8)
      continue;
    auto first = words.front();
    if (first.find_first_not_of("0123456789") == std::string::npos)
      lines.push_back(line);
  }
  return lines;
}
