// TRENTO: Reduced Thickness Event-by-event Nuclear Topology
// Copyright 2015 Jonah E. Bernhard, J. Scott Moreland
// MIT License

#include "collider.h"

#include <cmath>
#include <string>
#include <vector>

#include <boost/program_options/variables_map.hpp>

#include "fwd_decl.h"
#include "nucleus.h"

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>

using namespace std;


namespace trento {

namespace {

// Helper functions for Collider ctor.

// Create one nucleus from the configuration.
NucleusPtr create_nucleus(const VarMap& var_map, std::size_t index) {
  const auto& species = var_map["projectile"]
                        .as<std::vector<std::string>>().at(index);
  // PC: Variables for fine control of deformed woods saxon
  const auto& A = var_map["number-nucleons"].as<std::size_t>();
  const auto& R = var_map["woods-saxon-radius"].as<double>();
  const auto& a = var_map["woods-saxon-thickness"].as<double>();
  const auto& W = var_map["woods-saxon-omega"].as<double>();
  const auto& beta2 = var_map["beta2"].as<double>();
  const auto& beta3 = var_map["beta3"].as<double>();
  const auto& beta4 = var_map["beta4"].as<double>();

  const auto& nucleon_dmin = var_map["nucleon-min-dist"].as<double>();
  return Nucleus::create(species, nucleon_dmin, A, R, a, W, beta2, beta3, beta4);
}

// Determine the maximum impact parameter.  If the configuration contains a
// non-negative value for bmax, use it; otherwise, fall back to the minimum-bias
// default.
double determine_bmax(const VarMap& var_map,
    const Nucleus& A, const Nucleus& B, const NucleonCommon& nc) {
  auto bmax = var_map["b-max"].as<double>();
  if (bmax < 0.)
    bmax = A.radius() + B.radius() + nc.max_impact();
  return bmax;
}

// Determine the asymmetry parameter (Collider::asymmetry_) for a pair of
// nuclei.  It's just rA/(rA+rB), falling back to 1/2 if both radii are zero
// (i.e. for proton-proton).
double determine_asym(const Nucleus& A, const Nucleus& B) {
  double rA = A.radius();
  double rB = B.radius();
  double sum = rA + rB;
  if (sum < 0.1)
    return 0.5;
  else
    return rA/sum;
}

}  // unnamed namespace

// Lots of members to initialize...
// Several helper functions are defined above.
Collider::Collider(const VarMap& var_map)
    : nucleusA_(create_nucleus(var_map, 0)),
      nucleusB_(create_nucleus(var_map, 1)),
      nucleon_common_(var_map),
      entropy_dict_path(var_map.count("entropy-dict-dir") ? var_map["entropy-dict-dir"].as<fs::path>() : fs::path{}),
      output_path_(var_map.count("output") ? var_map["output"].as<fs::path>() : fs::path{}),
      nevents_(var_map["number-events"].as<int>()),
      calc_ncoll_(var_map["ncoll"].as<bool>()),
      bmin_(var_map["b-min"].as<double>()),
      bmax_(determine_bmax(var_map, *nucleusA_, *nucleusB_, nucleon_common_)),
      centralitymin_(var_map["centrality-min"].as<double>()),
      centralitymax_(var_map["centrality-max"].as<double>()),
      norm_(var_map["normalization"].as<double>()),
      asymmetry_(determine_asym(*nucleusA_, *nucleusB_)),
      event_(var_map),
      output_(var_map) {
  // Constructor body begins here.
  // Set random seed if requested.
          
  auto seed = var_map["random-seed"].as<int64_t>();
  if (seed > 0)
    random::engine.seed(static_cast<random::Engine::result_type>(seed));
  
  cout<<bmin_<<" "<<bmax_<<endl;
}

// See header for explanation.
Collider::~Collider() = default;

void Collider::run_events() {
    cout<<" run events "<<endl;

    // Helper to write the explicit binary-collision position list.
    // File format: one "x y" line per binary collision (midpoint of each pair).
    // Named ncoll_list{n}.dat in the output directory.
    auto write_ncoll_list = [this](int n) {
      if (!calc_ncoll_ || collision_points_.empty()) return;
      std::ostringstream fname;
      fname << "ncoll_list" << n << ".dat";
      fs::path fpath = output_path_ / fname.str();
      std::ofstream ofs(fpath.string());
      ofs << std::setprecision(10);
      for (const auto& pt : collision_points_)
        ofs << pt.first << " " << pt.second << "\n";
    };

    //Look up centrality - entropy dictionary
    if(centralitymin_ < 0. && centralitymax_ < 0.)
    {
        // The main event loop.
        for (int n = 0; n < nevents_; ++n) {
          // Sampling the impact parameter also implicitly prepares the nuclei for
          // event computation, i.e. by sampling nucleon positions and participants.
          auto collision_attr = sample_collision();
          double b = std::get<0>(collision_attr);
          int ncoll = std::get<1>(collision_attr);

          // Pass the prepared nuclei to the Event.  It computes the entropy profile
          // (thickness grid) and other event observables.
          event_.compute(*nucleusA_, *nucleusB_, nucleon_common_);


          // Write event data.
          cout << event_.multiplicity() <<endl;
          output_(n, b, ncoll, event_);
          write_ncoll_list(n);
        }

    }
    else{
        cout<<entropy_dict_path.string().c_str()<<endl;
        FILE *finput = fopen(entropy_dict_path.string().c_str(),"r");

        double entropy_read1,entropy_read2;
        double centrality_read1,centrality_read2;
        double entropy_min_final;
        double entropy_max_final;
        bool finishCheck = false;
        while(!finishCheck)
        {
            fscanf(finput,"%lf\t%lf\t%lf\t%lf\n",&centrality_read1,&centrality_read2,&entropy_read1,&entropy_read2);
            if(centralitymin_ == centrality_read1) entropy_max_final = entropy_read1*norm_;
            else if (centralitymin_ == centrality_read2) entropy_max_final = entropy_read2*norm_;

            if(centralitymax_ == centrality_read1)
            {entropy_min_final = entropy_read1*norm_;
                finishCheck = true;
            }
            else if(centralitymax_ == centrality_read2)
            {entropy_min_final = entropy_read2*norm_;
                finishCheck = true;
            }
        }
       // cout <<"check finished"<<endl;
        cout <<"entropy min " <<entropy_min_final <<" entropy max "<<entropy_max_final<<endl;


        // The main event loop.
        for (int n = 0; n < nevents_; ++n)
        {
            // Sampling the impact parameter also implicitly prepares the nuclei for
            // event computation, i.e. by sampling nucleon positions and participants.
            auto collision_attr = sample_collision();
            double b = std::get<0>(collision_attr);
            int ncoll = std::get<1>(collision_attr);

            // Pass the prepared nuclei to the Event.  It computes the entropy profile
            // (thickness grid) and other event observables.
            event_.compute(*nucleusA_, *nucleusB_, nucleon_common_);

            //if event is within the specified centrality range, output the events
            if(event_.multiplicity() > entropy_min_final && event_.multiplicity() < entropy_max_final)
            {
                // Write event data.
                cout << event_.multiplicity() <<endl;
                output_(n, b, ncoll, event_);
                write_ncoll_list(n);
            }
            else n--;
        }
    }
}

std::tuple<double, int> Collider::sample_collision() {
  // Sample impact parameters until at least one nucleon-nucleon pair
  // participates.  The bool 'collision' keeps track -- it is effectively a
  // logical OR over all possible participant pairs.
  // Returns the sampled impact parameter b, and binary collision number ncoll.
  collision_points_.clear();
  double b;
  int ncoll = 0;
  bool collision = false;

  do {
    // Sample b from P(b)db = 2*pi*b.
    b = std::sqrt(bmin_ * bmin_ + (bmax_ * bmax_ - bmin_ * bmin_) * random::canonical<double>());

    // Offset each nucleus depending on the asymmetry parameter (see header).
    nucleusA_->sample_nucleons(asymmetry_ * b);
    nucleusB_->sample_nucleons((asymmetry_ - 1.) * b);

    // Check each nucleon-nucleon pair.
    for (auto&& A : *nucleusA_) {
      for (auto&& B : *nucleusB_) {
        auto new_collision = nucleon_common_.participate(A, B);
        if (new_collision && calc_ncoll_) {
          ++ncoll;
          // Record midpoint of this binary collision for the explicit list.
          collision_points_.emplace_back(
              0.5*(A.x() + B.x()),
              0.5*(A.y() + B.y()));
        }
        collision = new_collision || collision;
      }
    }
  } while (!collision);

  return std::make_tuple(b, ncoll);
}

}  // namespace trento
