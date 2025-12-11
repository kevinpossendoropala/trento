// TRENTO: Reduced Thickness Event-by-event Nuclear Topology
// Copyright 2015 Jonah E. Bernhard, J. Scott Moreland
// MIT License

#include "random.h"


namespace trento { namespace random {

// Seed random number generator from hardware device.
Engine engine{std::random_device{}()};
Engine2 engine2{std::random_device{}()};
DistributionWrapper::DistributionWrapper(std::string dist, double k) {
  if (dist == "Gamma") {
    // unit mean; see nucleon.cxx: gamma_param_unit_mean
    // parameters to constructor are `alpha` and `beta`; from random.h:
    //   * The formula for the gamma probability density function is:
    //   * @f[
    //   *     p(x|\alpha,\beta) = \frac{1}{\beta\Gamma(\alpha)}
    //   *                         (x/\beta)^{\alpha - 1} e^{-x/\beta}
    //   * @f]
    // this corresponds to the shape-scale parametrization (https://en.wikipedia.org/wiki/Gamma_distribution), so the mean is `alpha * beta`
    p_gamma_ = std::unique_ptr<std::gamma_distribution<double>>{
      new std::gamma_distribution<double>(k, 1. / k)
     };
    }
    else if (dist == "LogNormal") {
    // parameters to constructor are `m` and `s`; from random.h:
    //   * The formula for the normal probability mass function is
    //   * @f[
    //   *     p(x|m,s) = \frac{1}{sx\sqrt{2\pi}}
    //   *                \exp{-\frac{(\ln{x} - m)^2}{2s^2}}
    //   * @f]
    // therefore the mean is `exp(m + s*s/2)` (https://en.wikipedia.org/wiki/Log-normal_distribution)
    p_lognormal_ = std::unique_ptr<std::lognormal_distribution<double>>{
      new std::lognormal_distribution<double>(0.0, k)  // XXX TODO: this should at least give a unit mean, but I don't know if it's a useful way to parametrize the distribution
     };
    }
    else {
      throw new std::runtime_error{"unrecognized distribution type"};
    }
}

double DistributionWrapper::operator()(Engine & engine) {
  double x;
 
  if (p_gamma_) {
    x = (*p_gamma_)(engine);
  }
  else if (p_lognormal_) {
    x = (*p_lognormal_)(engine);
  }
  else {
    throw new std::runtime_error{"unrecognized distribution type"};
  }
  
  return x;  
}

}}  // namespace trento::random