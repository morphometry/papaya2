// reuleaux: build a polygonal approximation of a Reuleaux triangle
// (width 1) and compute the Minkowski structure metrics q2..q9
// using the Papaya2 library.
//
// usage: reuleaux [N]
//   N: number of polygon edges per circular arc (default 100, >= 1)
#include <papaya2.hpp>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace papaya2;

int main(int argc, char **argv)
{
    int n = 100;
    if (argc > 2) {
        std::cerr << "usage: " << argv[0] << " [edges_per_arc]\n";
        return 1;
    }
    if (argc == 2) {
        n = std::atoi(argv[1]);
        if (n < 1) {
            std::cerr << "edges_per_arc must be a positive integer\n";
            return 1;
        }
    }

    const double pi = std::acos(-1.);
    // corners of an equilateral triangle with side length 1, counterclockwise
    std::vector<vec_t> corner;
    for (int k = 0; k < 3; ++k)
        corner.push_back({std::cos(2 * pi * k / 3) / std::sqrt(3.),
                          std::sin(2 * pi * k / 3) / std::sqrt(3.)});

    // each arc is centered at one corner, has radius 1 and connects the
    // other two corners.  the end point of each arc is the start point of
    // the next one, so it is omitted.  the vertices are ordered
    // counterclockwise.
    std::vector<vec_t> vertices;
    for (int k = 0; k < 3; ++k) {
        const vec_t &c = corner[k];
        const vec_t &start = corner[(k + 1) % 3];
        const double phi0 = std::atan2(start[1] - c[1], start[0] - c[0]);
        for (int i = 0; i < n; ++i) {
            const double phi = phi0 + (pi / 3) * i / n;
            vertices.push_back({c[0] + std::cos(phi), c[1] + std::sin(phi)});
        }
    }

    const auto imt = imt_polygon(vertices);

    std::cout << std::setprecision(10);
    std::cout << "# edges per arc: " << n << "\n";
    std::cout << "# area: " << imt.area() << " (exact: " << (pi - std::sqrt(3.)) / 2
              << ")\n";
    std::cout << "# perimeter: " << imt.perimeter() << " (exact: " << pi
              << ")\n";
    for (int s = 2; s <= 9; ++s)
        std::cout << "q" << s << " " << imt.msm(s) << "\n";
    return 0;
}
