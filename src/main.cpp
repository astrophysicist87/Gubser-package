#include <iostream>
#include <vector>

#include "gubser.h"

//===========================================================
// function prototypes
void order( std::vector<std::vector<double>> & contour );

//===========================================================
// main routine
int main()
{
  // Create a "Gubser" object using the following initial parameters
  double q = 5./32.;
  double T0 = 10.8;
  double H0 = 0.325;

  // create the object
  Gubser g(q, T0, H0);

  // Compute the contour here
  constexpr auto contour_quantity{ "Kn" };
  // auto contour = g.find_constant_T_contour(0.130);
  // auto contour = g.find_constant_Kn_contour(0.4197);
  auto contour = [&g, contour_quantity]()
                 {
                    if constexpr (contour_quantity == "T")
                      return g.find_constant_T_contour(0.130);
                    else if constexpr (contour_quantity == "Kn")
                      return g.find_constant_Kn_contour(0.4197);
                    else
                    {
                      abort();
                      return std::vector<std::vector<double>>{};
                    }
                 }();

  // rearrange points to make plotting easier
  order( contour );

  // std::cout << "\n\n\nContour:\n";
  for (auto & point : contour)
    std::cout /*<< "  "*/ << point[0] << "  " << point[1] << "\n";

  return 0;
}


//==========================================================================
// this function sorts the points in the contour in order to make it easier
// to plot the contour in a visually appealing way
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
