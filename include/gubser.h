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
    static constexpr double tau_max = 20.0, r_max = 20.0;
    static constexpr double dtau = 0.1, dr = 0.1;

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
    inline double rho_(double tau, double r)
    {
      return std::asinh( ( q2*(tau*tau - r*r) - 1. ) / (2.*q_*tau) );
    }

    double T_hat_(double rho)
    {
      double c = std::cosh(rho);
      double s = std::sinh(rho);
      double H0_by_9T0 = H0_ / (9.0 * T0_);

      double hyp2f1 = hypergeometric_2F1(3./2., 7./6., 5./2., -s*s);

      return T0_ * ( 1.0 + H0_by_9T0*s*s*s*hyp2f1 ) / std::pow(c, 2./3.);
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
      etaBYs_ = 0.75 * H0_ / fs_pow_025;
    }

    //==========================================================================
    // temperature (GeV)
    inline double T(double tau, double r)
    {
      // double rho_tau_r = rho(tau, r);
      // double c = std::cosh(rho_tau_r);
      // double s = std::sinh(rho_tau_r);
      // double H0_by_9T0 = H0_ / (9.0 * T0_);
      //
      // double hyp2f1 = hypergeometric_2F1(3./2., 7./6., 5./2., -s*s);
      //
      // return hbarc * T0_ * ( 1.0 + H0_by_9T0 * s * s * s * hyp2f1 )
      //         / ( fs_pow_025 * tau * std::pow(c, 2./3.) );
      return hbarc * T_hat_( rho_(tau, r) ) / ( fs_pow_025 * tau );
    }

    //==========================================================================
    // Knudsen number KN_\theta (dimensionless)
    double Kn(double tau, double r)
    {
      double prefactor = 5. * etaBYs_ * fs_pow_025 /  T_hat_( rho_(tau, r) );
      return prefactor * ( 1. + q2*(r*r+5.*tau*tau) )
                          / std::sqrt( 1. + 2.*q2*(tau*tau+r*r)
                                        + q4*(tau*tau-r*r)*(tau*tau-r*r) );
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

    double find_root( double xmin, double xmax,
                      std::function<double(double)> f )
    {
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

    std::vector<std::vector<double>> find_constant_T_contour(double T_in)
    {
      std::vector<std::vector<double>> result;
      for (double r = 0.0; r <= r_max + dr; r += dr)
      for (double tau = 0.001; tau <= tau_max + dtau; tau += dtau)
        if ((T(tau, r) - T_in)*(T(tau+dtau, r) - T_in) <= 0.0)
        {
          // std::cout << "Trying (r,tau) = " << r << " " << tau << ": "
          //           << T(tau, r) << "  " << T(tau+dtau, r) << "\n";
          // result.push_back( { r,
          //                     find_root( tau, tau + dtau,
          //                                [this, r, T_in]( double tau )
          //                                { return T(tau, r) - T_in; } ) }
          //                 );
          auto root = find_root( tau, tau + dtau,
                     [this, r, T_in]( double tau )
                     { return T(tau, r) - T_in; } );
          // make sure this is actually a root (allow wide marging since
          // bisection isn't guaranteed to be super accurate)
          if ( std::abs( T(tau, r) - T_in ) < 0.5*T_in )
            result.push_back( { r, root } );
        }
      return result;
    }

    std::vector<std::vector<double>> find_constant_Kn_contour(double Kn_in)
    {
      std::vector<std::vector<double>> result;
      for (double r = 0.0; r <= r_max + dr; r += dr)
      for (double tau = 0.001; tau <= tau_max + dtau; tau += dtau)
      {
        // std::cout << "Trying (r,tau) = " << r << " " << tau << ": "
        //           << Kn(tau, r) << "  " << Kn(tau+dtau, r) << "\n";
        if ((Kn(tau, r) - Kn_in)*(Kn(tau+dtau, r) - Kn_in) <= 0.0)
        {
          // std::cout << "Trying (r,tau) = " << r << " " << tau << ": "
          //           << Kn(tau, r) << "  " << Kn(tau+dtau, r) << "\n";
          auto root = find_root( tau, tau + dtau,
                     [this, r, Kn_in]( double tau )
                     { return Kn(tau, r) - Kn_in; } );
          // make sure this is actually a root (allow wide marging since
          // bisection isn't guaranteed to be super accurate)
          if ( std::abs( Kn(tau, r) - Kn_in ) < 0.5*Kn_in )
            result.push_back( { r, root } );
        }
      }
      return result;
    }

};
