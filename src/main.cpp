#include <iostream>
#include <vector>

#include "gubser.h"

void order( std::vector<std::vector<double>> & contour )
{
  // find bottom left point (identify leftmost, then choose lowest)
  std::vector<std::vector<double>> copy;
  auto min_it = std::min_element(contour.begin(), contour.end(),
                                [] (auto p1, auto p2)
                                { return ( ( p1[0] < p2[0]) ||
                                            ( p1[0] == p2[0] &&
                                              p1[1] < p2[1] ) ); } );
  if (min_it != contour.end())
  {
    copy.push_back( *min_it );
    contour.erase( min_it );
  }
  else
  {
    std::cout << "No bottom leftmost point found!  Crashing...\n";
    std::abort();
  }

  // find next closest point and iterate
  // (algorithm assumes fully connected contour)
  while ( !contour.empty() )
  {
    auto p = copy.back();
    min_it = std::min_element( contour.begin(), contour.end(),
                               [p] (auto p1, auto p2)
                               { return (
                                          (p[0]-p1[0])*(p[0]-p1[0]) +
                                          (p[1]-p1[1])*(p[1]-p1[1])
                                          <
                                          (p[0]-p2[0])*(p[0]-p2[0]) +
                                          (p[1]-p2[1])*(p[1]-p2[1])
                                        ); } );
    if (min_it != contour.end())
    {
      copy.push_back( *min_it );
      contour.erase( min_it );
    }
    else
    {
      std::cout << "No closest point found!  Crashing...\n";
      std::abort();
    }
  }

  // move sorted copy back into original contour object
  std::move( copy.begin(), copy.end(), std::back_inserter( contour ) );

  return;
}

int main()
{
  Gubser g(5./32., 10.8, 0.325);

  // std::cout << "Test: " << g.T(1.0, 0.0) << std::endl;
  // for (double x = 0.0; x < 10.0; x += 0.1)
  //   std::cout << x << "  "
  //             << g.hypergeometric_2F1(3./2., 7./6., 5./2., -x) << std::endl;
  //
  // for (double x = 0.001; x < 0.01; x += 0.001)
  //   std::cout << x << "  " << g.T(x, 0.0) << std::endl;

  // g.find_roots();

  // std::cout << "\n\n\nContour:\n";
  // auto contour = g.find_constant_T_contour(0.130);
  auto contour = g.find_constant_Kn_contour(0.4197);

  // rearrange points to make plotting easier
  order( contour );

  for (auto & point : contour)
    std::cout << "  " << point[0] << "  " << point[1] << "\n";

  // for (double tau = 0.001; tau < 1.0; tau += 0.001)
  //   std::cout << tau << "  " << g.Kn(tau, 20.0) << std::endl;

  return 0;
}
