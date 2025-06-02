#include <iostream>

#include "gubser.h"

int main()
{
  Gubser g(5./32., 10.8, 0.33);

  // std::cout << "Test: " << g.T(1.0, 0.0) << std::endl;
  // for (double x = 0.0; x < 10.0; x += 0.1)
  //   std::cout << x << "  "
  //             << g.hypergeometric_2F1(3./2., 7./6., 5./2., -x) << std::endl;
  //
  // for (double x = 0.001; x < 0.01; x += 0.001)
  //   std::cout << x << "  " << g.T(x, 0.0) << std::endl;

  // g.find_roots();

  std::cout << "\n\n\nContour:\n";
  auto contour = g.find_constant_T_contour(0.130);
  for (auto & point : contour)
    std::cout << "  " << point[0] << "  " << point[1] << "\n";

  return 0;
}
