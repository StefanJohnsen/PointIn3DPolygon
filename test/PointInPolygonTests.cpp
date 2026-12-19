// Build from test with cl /std:c++17 /EHsc /O2 PointInPolygonTests.cpp

#include <algorithm>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../PointInPolygon.h"

using pip::Point;
using std::runtime_error;
using std::size_t;
using std::string;
using std::to_string;
using std::vector;
using Polygon = vector<Point>;

int main()
{
    size_t passed = 0;
    size_t failed = 0;

    const auto test = [&](const string& name, auto run)
    {
        try
        {
            run();
            ++passed;
            std::cout << "PASS  " << name << '\n';
        }
        catch (const std::exception& error)
        {
            ++failed;
            std::cerr << "FAIL  " << name << "  " << error.what() << '\n';
        }
    };

    test("A point near a corner keeps its side of the ray", []
    {
        constexpr double h = 0.5 * pip::epsilon;
        Polygon square{{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}};

        for (int winding = 0; winding < 2; ++winding)
        {
            for (size_t i = 0; i < square.size(); ++i)
            {
                if (!pip::pointInPolygon(square, Point{h, h, 0}) || pip::pointInPolygon(square, Point{-h, h, 0}))
                    throw runtime_error("Reversing or rotating the square changed the crossing");

                std::rotate(square.begin(), square.begin() + 1, square.end());
            }

            std::reverse(square.begin(), square.end());
        }
    });

    test("A short edge still crosses the ray through the center", []
    {
        constexpr double h = 0.25 * pip::epsilon;
        Polygon face{{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {0, 1 + h, 0}, {0, 1 - h, 0}};

        for (int winding = 0; winding < 2; ++winding)
        {
            if (!pip::pointInPolygon(face, Point{1, 1, 0}))
                throw runtime_error("The short edge removed one of the two crossings");

            std::reverse(face.begin(), face.end());
        }
    });

    test("Inside and outside a small inclined face in both windings", []
    {
        constexpr double a = 1'000'000.0;
        constexpr double b = a + 0.0001;
        constexpr double mid = (a + b) * 0.5;

        Polygon face{{a, a, a}, {b, b, a}, {b, b, b}, {a, a, b}};

        const Point inside{mid, mid, mid};
        const Point outside{mid, mid, b + 0.0001};

        for (int winding = 0; winding < 2; ++winding)
        {
            if (!pip::pointInPolygon(face, inside) || pip::pointInPolygon(face, outside))
                throw runtime_error("Incorrect classification on the inclined face");

            std::reverse(face.begin(), face.end());
        }
    });

    test("Shallow line intersection in both directions", []
    {
        const Point p{250'000, 0, 0};
        const Point ray{1, 0, 0};

        for (const double height : {0.001, 0.006, 0.125})
        {
            Point a{0, -height, 0};
            Point b{1'000'000, height, 0};

            for (int direction = 0; direction < 2; ++direction)
            {
                double edge = 0.0;
                double distance = 0.0;

                if (!pip::lineIntersect(a, pip::subtract(b, a), p, ray, edge, distance))
                    throw runtime_error("Missed a shallow crossing");

                if (!pip::equal(edge, 0.5, 1e-12) || !pip::equal(distance, 250'000, 1e-8))
                    throw runtime_error("Reversing the edge moved its crossing");

                std::swap(a, b);
            }
        }
    });

    test("Ray crossing a nearly parallel triangle edge", []
    {
        const Point inside{250'000, 0, 0};
        const Point outside{750'000, 0, 0};

        for (const double height : {0.001, 0.006, 0.125})
        {
            Polygon triangle{{0, -height, 0}, {1'000'000, height, 0}, {0, 1, 0}};

            for (int winding = 0; winding < 2; ++winding)
            {
                for (size_t i = 0; i < triangle.size(); ++i)
                {
                    if (!pip::pointInPolygon(triangle, inside) || pip::pointInPolygon(triangle, outside))
                        throw runtime_error("Incorrect classification at height " + to_string(height));

                    std::rotate(triangle.begin(), triangle.begin() + 1, triangle.end());
                }

                std::reverse(triangle.begin(), triangle.end());
            }
        }
    });

    test("Parallel lines and a shared origin", []
    {
        const Point a{0, 0, 0};
        const Point b{0, 1, 0};

        const Point x{1, 0, 0};
        const Point y{0, 1, 0};

        double t1 = 1.0;
        double t2 = 1.0;

        if (pip::lineIntersect(a, x, b, x, t1, t2) || pip::lineIntersect(a, Point{}, b, x, t1, t2))
            throw runtime_error("Expected no crossing for parallel lines or a zero direction");

        if (!pip::lineIntersect(a, x, a, y, t1, t2) || t1 != 0.0 || t2 != 0.0)
            throw runtime_error("Expected zero parameters at a shared origin");
    });

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
