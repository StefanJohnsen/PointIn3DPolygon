// Build from test with cl /std:c++17 /EHsc /O2 PointInPolygonTests.cpp
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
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

    test("Small inclined face far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        constexpr double step = 0.0001;
        constexpr double b = a + step;
        constexpr double c = a + 2 * step;
        constexpr double d = a + 0.5 * step;

        Polygon face{{a, a, a}, {b, b, a}, {c, c, b}, {d, d, b}};

        // The YZ projection is a trapezoid. Use the actual widths after rounding at this offset.
        const double width = b - a;
        const double twiceArea = (width + (c - d)) * width;

        for (int winding = 0; winding < 2; ++winding)
        {
            const double sign = winding == 0 ? 1.0 : -1.0;
            const double area = sign * twiceArea;
            const double component = sign * std::sqrt(0.5);

            for (size_t i = 0; i < face.size(); ++i)
            {
                if (!pip::equal(pip::polygonAreaVector(face), Point{-area, area, 0}, twiceArea * 1e-12))
                    throw runtime_error("Incorrect area vector at start vertex " + to_string(i));

                if (!pip::equal(pip::normalPolygon(face), Point{-component, component, 0}, 1e-12))
                    throw runtime_error("Incorrect normal at start vertex " + to_string(i));

                std::rotate(face.begin(), face.begin() + 1, face.end());
            }

            std::reverse(face.begin(), face.end());
        }
    });

    test("Collinear points far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        const Polygon line{{a, a, 0}, {a + 1, a + 1, 0}, {a + 0.125, a + 0.125, 0},
                           {a + 0.00001, a + 0.00001, 0}};

        if (!pip::equal(pip::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected the default normal for collinear points");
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

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
