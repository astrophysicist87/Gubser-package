#pragma once
#include <cmath>
#include <numbers>
#include <vector>

#include <boost/math/special_functions/gamma.hpp>
#include "boost/math/special_functions/hypergeometric_pFq.hpp"
#include <boost/math/tools/roots.hpp>

#include "gsl/gsl_sf_hyperg.h"

class Gubser
{
  private:

    // physical constants
    static constexpr double hbarc = 0.197326;
    static constexpr double hbarc2 = hbarc*hbarc;
    static constexpr double hbarc3 = hbarc2*hbarc;
    static constexpr double fstar = 11.0;

    // free parameters
    double q_{};
    double T0_{};
    double H0_{};

    // alternative free parameters
    double e0_{};
    double etaBYs_{};

    // auxiliary quantities
    double q2{}, q4{};
    const double fs_pow_025 = std::pow(fstar, 0.25);

    //==========================================================================
    double rho(double tau, double r)
    {
      return std::asinh( ( q2*(tau*tau - r*r) - 1. ) / (2.*q_*tau) );
    }

  public:

    //==========================================================================
    // constructor
    Gubser(double q, double T0, double H0)
      : q_{q},
        T0_{T0},
        H0_{H0}
    {
      q2 = q_*q_;
      q4 = q2*q2;
    }

    //==========================================================================
    // temperature (GeV)
    double T(double tau, double r)
    {
      double rho_tau_r = rho(tau, r);
      double c = std::cosh(rho_tau_r);
      double s = std::sinh(rho_tau_r);
      double H0_by_9T0 = H0_ / (9.0 * T0_);

// std::cout << "s = " << s << std::endl;
// std::cout << "-s^2 = " << -s*s << std::endl;
// std::cout << "2F1(...) = "
//           << boost::math::hypergeometric_pFq({3./2., 7./6.}, {5./2.}, -s*s) << std::endl;
// std::cout << "2F1(...) = "
//           << gsl_sf_hyperg_2F1(3./2., 7./6., 5./2., -s*s) << std::endl;
//
//       double hyp2f1 = gsl_sf_hyperg_2F1(3./2., 7./6., 5./2., -s*s);

      double hyp2f1 = hypergeometric_2F1(3./2., 7./6., 5./2., -s*s);

      return hbarc * T0_ * ( 1.0 + H0_by_9T0 * s * s * s * hyp2f1 )
              / ( fs_pow_025 * tau * std::pow(c, 2./3.) );
    }

    //==========================================================================
    // energy density (GeV / fm^3)
    double e(double tau, double r)
    {
      double TG = T(tau, r);
      return fstar * TG * TG * TG * TG / hbarc3;
    }

    //==========================================================================
    // flow (contravariant)
    double u_tau(double tau, double r)
    {
      double ur = u_r(tau, r);
      return std::sqrt(1 + ur*ur);
    }

    double u_r(double tau, double r)
    {
      return 2.*q_*q_*r*tau
              / std::sqrt( 1. + 2.*q2*(tau*tau+r*r)
                            + q4*(tau*tau-r*r)*(tau*tau-r*r) );
    }

    double hypergeometric_2F1(double a, double b, double c, double z)
    {
//      typedef boost::multiprecision::mpfr_float mp_type;
//      mp_type result = boost::math::hypergeometric_pFq_precision(
//  { mp_type(a), mp_type(b) }, { mp_type(c) }, mp_type(z), 6, 10.0
//  );
//      return static_cast<double>(result);

        using std::numbers::pi;
        using boost::math::tgamma;
        using boost::math::hypergeometric_pFq;
        double result = 0.0;
        if ( std::abs(z) < 0.75 )
          result = hypergeometric_pFq({a, b}, {c}, z);
        else
        {
          double ga = tgamma(a), gb = tgamma(b), gc = tgamma(c);
          double gca = tgamma(c-a), gcb = tgamma(c-b);
          double gab1 = tgamma(a-b+1), gba1 = tgamma(b-a+1);
          double one_m_z = 1.0 - z;
          result = std::pow(one_m_z, -a) / (gb * gca * gab1)
                    * hypergeometric_pFq({a, c-b}, {a-b+1.0}, 1.0/one_m_z)
                 - std::pow(one_m_z, -b) / (ga * gcb * gba1)
                    * hypergeometric_pFq({b, c-a}, {b-a+1.0}, 1.0/one_m_z);
          result *= pi * gc / std::sin( pi * (b - a) );
        }
        return result;

    }

    // double find_root(double f0, double x0, double xmin, double xmax)
    // {
    //   using namespace boost::math::tools;
    //   double guess = x0;
    //   double min = xmin;
    //   double max = xmax;
    //   const int digits = std::numeric_limits<double>::digits;
    //   int get_digits = static_cast<int>(digits * 0.4);
    //   std::uintmax_t maxit = 20;
    //   double result = halley_iterate(
    //     [f0](const double& g)
    //     { return std::make_tuple(g * g * g - f0, 3 * g * g, 6 * g); },
    //     guess, min, max, get_digits, maxit);
    //   return result;
    // }

    double find_root( double xmin, double xmax,
                      std::function<double(double)> f )
    {
      // using namespace boost::math::tools;
      // double guess = x0;
      // double min = xmin;
      // double max = xmax;
      // double factor = 2;
      //
      // const std::uintmax_t maxit = 20;
      // std::uintmax_t it = maxit;
      // bool is_rising = true;
      // int digits = std::numeric_limits<double>::digits;
      // int get_digits = digits - 3;
      // eps_tolerance<double> tol(get_digits);             // Set the tolerance.
      // std::pair<double, double> r
      //   = bracket_and_solve_root( cbrt_functor_noderiv<double>(x),
      //                             guess, factor, is_rising, tol, it );
      // return r.first + (r.second - r.first)/2;
      using boost::math::tools::bisect;
      double from = xmin;
      double to = xmax;
      std::pair<double, double> result
        = bisect( f, from, to,
                  []( double min, double max )
                  { return std::abs(min - max) <= 0.000001; } );
      double root = (result.first + result.second) / 2;
      return root;
    }

    // void find_roots()
    // {
    //   const double dx = 0.1;
    //   // for (double x0 = dx; x0 <= 20 + dx; x0 += dx)
    //   //   std::cout << x0 << " " << find_root(500.0, x0, dx, 20 + dx) << "\n";
    //   std::cout << "Roots:\n";
    //   for (double x0 = 0.001; x0 <= 10 + dx; x0 += dx)
    //     if ((T(x0, 0.0) - 0.130)*(T(x0+dx, 0.0) - 0.130) <= 0.0)
    //       std::cout << "\t" << x0 << " " << find_root(x0, x0 + dx) << "\n";
    //     // else
    //     //   std::cout << "\tNo roots between " << x0 << " and " << x0+dx << "\n";
    // }

    std::vector<std::vector<double>> find_constant_T_contour(double Tin)
    {
      std::vector<std::vector<double>> result;
      const double tau_max = 20.0, r_max = 20.0;
      const double dtau = 0.1, dr = 0.1;
      for (double r = 0.0; r <= r_max + dr; r += dr)
      for (double tau = 0.001; tau <= tau_max + dtau; tau += dtau)
        if ((T(tau, r) - Tin)*(T(tau+dtau, r) - Tin) <= 0.0)
        {
          // std::cout << "Trying (r,tau) = " << r << " " << tau << ": "
          //           << T(tau, r) << "  " << T(tau+dtau, r) << "\n";
          result.push_back( { r,
                              find_root( tau, tau + dtau,
                                         [this, r, Tin]( double tau )
                                         { return T(tau, r) - Tin; } ) }
                          );
        }
      return result;
    }

};
