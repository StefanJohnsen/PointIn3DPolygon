// Build from test with cl /std:c++17 /EHsc /O2 PointInPolygonTests.cpp
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../PointInPolygon.h"

using pip::Point;
using pip::TurnDirection;
using pip::Vector;
using std::runtime_error;
using std::size_t;
using std::string;
using std::to_string;
using std::vector;
using Polygon = vector<Point>;

static void checkTriangleArea(Polygon triangle, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto area = pip::multiply(expected, -1.0);
        const auto normal = pip::zero(area, 0.0) ? Point{0, 0, 1} : pip::normalize(area);

        for (size_t i = 0; i < triangle.size(); ++i)
        {
            const auto cross = pip::triangleAreaVector(triangle[0], triangle[1], triangle[2]);

            if (!pip::equal(cross, expected, 0.0))
                throw runtime_error("Incorrect cross product at start vertex " + to_string(i));

            if (!pip::equal(pip::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Incorrect triangle winding at start vertex " + to_string(i));

            triangle.push_back(triangle.front());

            if (!pip::equal(pip::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Closing the triangle changed its area vector");

            if (!pip::equal(pip::normalPolygon(triangle), normal, 1e-12))
                throw runtime_error("Incorrect triangle normal at start vertex " + to_string(i));

            triangle.pop_back();
            std::rotate(triangle.begin(), triangle.begin() + 1, triangle.end());
        }

        std::reverse(triangle.begin(), triangle.end());
        expected = area;
    }
}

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

    test("Length and distance when the squared length is out of range", []
    {
        for (const double scale : {1e-200, 1e-160, 1e200})
        {
            const Point p{3 * scale, 0, -4 * scale};
            const Point q{0, 0, -4 * scale};

            if (!pip::equal(pip::magnitude(p) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the length of a scaled 3-4-5 triangle");

            if (!pip::equal(pip::distance(Point{p.x, 0, 0}, q) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the distance between scaled points");

            if (!pip::equal(pip::normalize(p), Point{0.6, 0, -0.8}, 1e-15))
                throw runtime_error("Scaling a vector changed its direction");
        }
    });

    test("Distance beyond the range of the input coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        constexpr float largest = (std::numeric_limits<float>::max)();
        const Position32 a{-largest, 0, 0}, b{largest, 0, 0};

        if (pip::distance(a, b) != 2.0 * largest)
            throw runtime_error("The coordinate difference must be computed in double");
    });

    test("Normalize a vector whose length exceeds double range", []
    {
        constexpr double largest = (std::numeric_limits<double>::max)();
        const Vector v{largest, -largest, 0};
        const double component = std::sqrt(0.5);

        if (pip::magnitude(largest, 0, 0) != largest || !std::isinf(pip::magnitude(v)))
            throw runtime_error("Incorrect length near the largest double");

        if (!pip::equal(pip::normalize(v), Vector{component, -component, 0}, 1e-15))
            throw runtime_error("Expected a unit vector even when the length overflows");
    });

    test("Normalize the smallest nonzero components", []
    {
        constexpr double smallest = std::numeric_limits<double>::denorm_min();
        const Point v{0, smallest, -smallest};
        const double component = std::sqrt(0.5);

        if (pip::magnitude(v) != smallest || pip::distance(v, Point{}) != smallest)
            throw runtime_error("Expected the length to round to the smallest positive double");

        if (!pip::equal(pip::normalize(v), Point{0, component, -component}, 1e-15))
            throw runtime_error("Lost the direction of a subnormal vector");

        if (!pip::zero(pip::normalize(Point{}), 0.0))
            throw runtime_error("The zero vector must remain zero");
    });

    test("Polygon normal with a finite area but an overflowing squared area", []
    {
        constexpr double side = 1e100;
        const Polygon square{{0, 0, 0}, {side, 0, 0}, {side, side, 0}, {0, side, 0}};

        if (!pip::equal(pip::normalPolygon(square), Point{0, 0, -1}, 1e-15))
            throw runtime_error("Lost the normal of a large square");
    });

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

    test("Thin triangle with nearly equal products", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Polygon triangle{{0, 0, 0}, {x, x + step, 0}, {x + step, x + 2 * step, 0}};

        checkTriangleArea(triangle, {0, 0, -step * step});
    });

    test("Cancellation in all three components of the triangle area", []
    {
        constexpr double n = 134'217'728.0;
        checkTriangleArea({{0, 0, 0}, {n, n + 1, n + 2}, {n + 1, n + 2, n + 3}}, {-1, 2, -1});
    });

    test("Triangle area lost when subtracting the first vertex", []
    {
        constexpr double x = 1e16;
        checkTriangleArea({{1, 0, 0}, {x, x, 0}, {2, 1, 0}}, {0, 0, -1});
    });

    test("Collinear triangles keep the default normal in both windings", []
    {
        checkTriangleArea({{0, 0, 0}, {1'000'000, 3'000'000, 0}, {0.03, 0.09, 0}}, {});

        constexpr double t = 128.00000000000045;
        checkTriangleArea({{0, 0, 0}, {t, t, 3 * t}, {2048, 2048, 6144}}, {});
    });

    test("Triangle area when its squared magnitude is out of range", []
    {
        for (const int exponent : {-400, 400})
        {
            const double side = std::ldexp(1.0, exponent);
            const auto area = pip::triangleAreaVector(Point{}, Point{side, 0, 0}, Point{0, side, 0});

            if (!pip::equal(area, Point{0, 0, side * side}, 0.0))
                throw runtime_error("Incorrect scaled cross product");
        }
    });

    test("Thin triangle with very different coordinate scales", []
    {
        const double x = std::ldexp(1.0, 700);
        const double y = std::ldexp(1.0, -700);
        checkTriangleArea({{0, 0, 0}, {x, 0, 0}, {x / 2, y, 0}}, {0, 0, 1});
    });

    test("Collinear points far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        const Polygon line{{a, a, 0}, {a + 1, a + 1, 0}, {a + 0.125, a + 0.125, 0},
                           {a + 0.00001, a + 0.00001, 0}};

        if (!pip::equal(pip::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected the default normal for collinear points");
    });

    test("Turn at the distance limit", []
    {
        const Point normal{0, 0, 1};
        constexpr double limit = 1e-6;

        const Point inside{0.5, std::nextafter(limit, 0.0), 0};
        const Point boundary{0.5, limit, 0};
        const Point outside{0.5, std::nextafter(limit, 1.0), 0};

        for (const double length : {1.0, 3.0, 1000.0})
        {
            const Point u{length, 0, 0};

            if (pip::turn(Point{}, u, normal, inside, limit) != TurnDirection::NoTurn ||
                pip::turn(Point{}, u, normal, boundary, limit) != TurnDirection::NoTurn ||
                pip::turn(Point{}, u, normal, outside, limit) != TurnDirection::Left)
            {
                throw runtime_error("The distance limit must include its boundary");
            }
        }
    });

    test("Unit determinant in a tilted plane", []
    {
        // The two products in each nonzero cross component differ by one at a scale of 1e16.
        const Point a{};
        const Point b{100000000, 100000001, 100000000};
        const Point q{100000001, 100000002, 100000001};

        const auto normal = pip::normalize(Point{-1, 0, 1});

        if (pip::turn(a, b, normal, q, 0.0) != TurnDirection::Right ||
            pip::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            pip::turnOnLine(a, b, normal, b, 0.0) != TurnDirection::NoTurn)
        {
            throw runtime_error("Lost the orientation of a nearly collinear triple");
        }
    });

    test("Turn recovers coordinate differences", []
    {
        // Subtracting one from 1e16 rounds back to 1e16 in double.
        const Point a{1, 0, 0}, b{1e16, 1e16, 0}, q{2, 1, 0};
        const Point normal{0, 0, 1};

        if (pip::turnOnLine(a, b, normal, q, 0.0) != TurnDirection::Right ||
            pip::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            pip::turn(a, Point{1, 1, 0}, normal, b, 0.0) != TurnDirection::Left)
        {
            throw runtime_error("Rounding a coordinate difference erased a turn");
        }
    });

    test("Turn across extreme scales", []
    {
        const Point normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, 0, 0};
            const Point q{0, scale, 0};

            if (pip::turn(Point{}, u, normal, q, 0.0) != TurnDirection::Left ||
                pip::turn(Point{}, u, normal, q, scale) != TurnDirection::NoTurn ||
                pip::turn(Point{}, u, normal, q, 0.5 * scale) != TurnDirection::Left)
            {
                throw runtime_error("Scaling the geometry changed the turn");
            }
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

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
