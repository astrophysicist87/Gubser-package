#pragma once
#include <cmath>
#include <numbers>

#include <boost/math/special_functions/gamma.hpp>
#include "boost/math/special_functions/hypergeometric_pFq.hpp"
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

std::cout << "s = " << s << std::endl;
std::cout << "-s^2 = " << -s*s << std::endl;
std::cout << "2F1(...) = "
          << boost::math::hypergeometric_pFq({3./2., 7./6.}, {5./2.}, -s*s) << std::endl;
std::cout << "2F1(...) = "
          << gsl_sf_hyperg_2F1(3./2., 7./6., 5./2., -s*s) << std::endl;

      double hyp2f1 = gsl_sf_hyperg_2F1(3./2., 7./6., 5./2., -s*s);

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


};
