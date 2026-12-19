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

static void checkPolygonArea(Polygon polygon, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto normal = pip::normalize(expected);

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            if (!pip::equal(pip::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Incorrect polygon area vector at start vertex " + to_string(i));

            if (!pip::clockwiseOriented(polygon, normal))
                throw runtime_error("Incorrect polygon winding at start vertex " + to_string(i));

            polygon.push_back(polygon.front());

            if (!pip::equal(pip::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Closing the polygon changed its area vector");

            if (!pip::equal(pip::normalPolygon(polygon), normal, 1e-12))
                throw runtime_error("Incorrect polygon normal at start vertex " + to_string(i));

            polygon.pop_back();
            std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
        }

        std::reverse(polygon.begin(), polygon.end());
        expected = pip::multiply(expected, -1.0);
    }
}

static void checkIntersection(Point a, Point b, Point c, Point d, const Point& normal, bool expected)
{
    for (int order = 0; order < 2; ++order)
    {
        for (const auto& n : {normal, pip::multiply(normal, -1.0)})
        {
            if (pip::lineIntersectLine(a, b, c, d, n) != expected ||
                pip::lineIntersectLine(b, a, c, d, n) != expected ||
                pip::lineIntersectLine(a, b, d, c, n) != expected ||
                pip::lineIntersectLine(b, a, d, c, n) != expected)
            {
                throw runtime_error(expected ? "Missed a segment intersection" : "Unexpected segment intersection");
            }
        }

        std::swap(a, c);
        std::swap(b, d);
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

    test("Centroid tolerance is independent of normal length", []
    {
        constexpr double e = pip::epsilon;
        const Polygon face{{0, 0, 1}, {4 * e, 0, 1}, {0, 2 * e, 1}};
        const Polygon thin{{0, 0, 1}, {4 * e, 0, 1}, {0, e / 8, 1}};
        const Point expected{4 * e / 3, 2 * e / 3, 1};

        for (const double z : {1.0, -1e-200, 1e200})
        {
            const Point normal{0, 0, z};

            if (!pip::equal(pip::centroidPolygon(face, normal), expected, e * 0.01))
                throw runtime_error("Scaling the normal erased a valid centroid");

            if (!pip::zero(pip::centroidPolygon(thin, normal), 0.0))
                throw runtime_error("Scaling the normal changed the area threshold");
        }
    });

    test("Distance to a long segment is independent of the starting endpoint", []
    {
        const Point a{-1e16, -1e16, 0}, b{};
        const Point on{-1, -1, 0}, off{-1, -1, 2 * pip::epsilon};

        if (!pip::pointOnLine(on, a, b) || !pip::pointOnLine(on, b, a))
            throw runtime_error("Lost a point just before the end of a long segment");

        if (pip::pointOnLine(off, a, b) || pip::pointOnLine(off, b, a))
            throw runtime_error("Accepted a point too far from a long segment");
    });

    test("Perpendicular distance at a diagonal sector boundary", []
    {
        const Point p{}, u{1, 1, 0}, v{-1, 1, 0}, normal{0, 0, 1};
        constexpr double e = pip::epsilon;

        // These points are both inside the coordinate box. Only the first is within epsilon of the ray.
        if (!pip::pointInSector(p, u, v, {0.5 * e, -0.5 * e, 0}, normal) ||
            pip::pointInSector(p, u, v, {0.9 * e, -0.9 * e, 0}, normal))
        {
            throw runtime_error("The vertex shortcut changed the perpendicular distance limit");
        }
    });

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

    test("A midpoint on a long edge preserves the area of a thin triangle", []
    {
        // At the larger scale even individual Newell products exceed the range of double.
        for (const double step : {1024.0, std::ldexp(1.0, 490)})
        {
            const double x = 100'000'000.0 * step;
            const Point b{x, x + step, 0}, c{x + step, x + 2 * step, 0};
            const Point midpoint{b.x / 2, b.y / 2, 0};

            checkPolygonArea({Point{}, midpoint, b, c}, {0, 0, step * step});
        }
    });

    test("Subdividing a thin polygon far from the origin preserves its area", []
    {
        constexpr double origin = 0x1p58;
        constexpr double x = 100'000'000.0 * 1024.0;
        const Point a{origin, -origin, 0}, b{origin + x, -origin + x + 1024, 0};
        const Point c{b.x + 1024, b.y + 1024, 0};
        const Point p{(a.x + b.x) / 2, (a.y + b.y) / 2, 0};
        const Point q{(a.x + c.x) / 2, (a.y + c.y) / 2, 0};

        checkPolygonArea({a, p, b, c, q}, {0, 0, 1024.0 * 1024.0});
    });

    test("A small projected area survives beside two large components", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{x, x + step, 0}, c{x + step, x + 2 * step, x};
        const Point midpoint{b.x / 2, b.y / 2, 0};

        checkPolygonArea({Point{}, midpoint, b, c}, {-x * (x + step), x * x, step * step});
    });

    test("A thin parallelogram keeps its winding in a tilted plane", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 268'435'456.0 * step;
        constexpr double area = 2 * step * step;

        // In z = x + y the XY determinant is -step squared, independent of x.
        const Point u{x, x + step, 2 * x + step}, v{step, step, 2 * step};
        const Point corner{x + step, x + 2 * step, 2 * x + 3 * step};

        checkPolygonArea({Point{}, u, corner, v}, {-area, -area, area});
    });

    test("A concave polygon keeps its normal at every start vertex", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{4 * x, 4 * (x + step), 0}, c{x + step, x + 2 * step, 0}, d{4 * step, 4 * step, 0};

        checkPolygonArea({Point{}, b, c, d}, {0, 0, 8 * step * step});
    });

    test("A finite polygon area survives an overflowing coordinate difference", []
    {
        const double x = std::ldexp(1.0, 1023);
        const double y = std::ldexp(1.0, -1023);

        checkPolygonArea({{x, 0, 0}, {0, y, 0}, {-x, 0, 0}, {0, -y, 0}}, {0, 0, -4});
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

    test("Closest vertex with nearly equal squared distances", []
    {
        const Vector normal{0, 0, 1};

        const vector<Vector> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Vector> right{{4096, 1, 0}, {4096, 0, 0}, {4097, 0, 0}, {4097, 1, 0}};

        if (pip::getClosestVertex(right, left.front(), normal) != 1)
            throw runtime_error("Expected the vertex at distance 4096");

        const auto [i, j] = pip::getClosestVertex(right, left, normal);

        if (i != 1 || j != 0)
            throw runtime_error("Expected the shortest connection between the rectangles");
    });

    test("Convex and reflex sectors with short and long edges", []
    {
        const Point p{0, 0, 0};
        const Point normal{0, 0, 1};

        constexpr double within = 0.5 * pip::epsilon;
        constexpr double beyond = 2.0 * pip::epsilon;

        for (const double length : {0.001, 1000.0})
        {
            const Point u{length, 0, 0};
            const Point v{0, length, 0};

            if (!pip::pointInSector(p, u, v, p, normal) || !pip::pointInSector(p, u, v, u, normal) ||
                !pip::pointInSector(p, u, v, v, normal))
            {
                throw runtime_error("Sector excluded its vertex or boundary");
            }

            if (!pip::pointInSector(p, u, v, {1, -within, 0}, normal) ||
                pip::pointInSector(p, u, v, {-beyond, 1, 0}, normal))
            {
                throw runtime_error("Incorrect 90 degree sector for edge length " + to_string(length));
            }

            if (!pip::pointInSector(p, v, u, {within, 1, 0}, normal) ||
                pip::pointInSector(p, v, u, {1, beyond, 0}, normal))
            {
                throw runtime_error("Incorrect 270 degree sector for edge length " + to_string(length));
            }
        }
    });

    test("Nearly coincident sector boundaries in a tilted plane", []
    {
        // Each nonzero cross component is the difference of two products that round to the same double.
        constexpr double n = 134'217'728.0;
        const Point p{5, 1, 5}, q{5, 11, 5};
        const Point u{n, n + 1, n}, v{n + 1, n + 2, n + 1};
        const auto normal = pip::normalize(Point{-1, 0, 1});
        const auto reversed = pip::multiply(normal, -1.0);

        if (!pip::pointInSector(p, u, v, q, normal) || pip::pointInSector(p, v, u, q, normal))
            throw runtime_error("Lost the reflex sector when the cross product rounded to zero");

        if (pip::pointInSector(p, u, v, q, reversed) || !pip::pointInSector(p, v, u, q, reversed))
            throw runtime_error("Reversing the normal did not reverse the sector");
    });

    test("A narrow sector still uses distance tolerance at its boundaries", []
    {
        constexpr double eps = pip::epsilon;
        const Point p{}, normal{0, 0, 1};
        const Point u{1, 0, 0}, v{1, -0.25 * eps, 0};
        const Point middle{16, -2 * eps, 0}, nearEdge{16, -0.5 * eps, 0};

        if (!pip::pointInSector(p, u, v, {0, 1, 0}, normal))
            throw runtime_error("Distance tolerance erased the reflex sector");

        if (pip::pointInSector(p, u, v, middle, normal) || !pip::pointInSector(p, v, u, middle, normal))
            throw runtime_error("Misclassified a point between the two rays");

        if (!pip::pointInSector(p, u, v, nearEdge, normal) ||
            !pip::pointInSector(p, v, u, nearEdge, normal))
        {
            throw runtime_error("Excluded a point within tolerance of the common boundary");
        }
    });

    test("Sector direction across extreme scales", []
    {
        const Point p{}, q{0, 1, 0}, normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, scale, 0}, v{scale, 0.5 * scale, 0};

            if (!pip::pointInSector(p, u, v, q, normal) || pip::pointInSector(p, v, u, q, normal))
                throw runtime_error("Scaling the boundary vectors changed the sector");
        }
    });

    test("Crossing near the end of a long segment", []
    {
        const Point a{-1000, 0, 0};
        const Point b{0.001, 0, 0};
        const Point p{0.00099, 0, 0};
        const Point c{p.x, -1, 0};
        const Point d{p.x, 1, 0};
        const Point normal{0, 0, 1};

        if (!pip::pointOnLine(p, a, b) || !pip::pointOnLine(p, b, a))
            throw runtime_error("Missed a point just inside the segment");

        if (!pip::lineIntersectLine(a, b, c, d, normal) || !pip::lineIntersectLine(b, a, c, d, normal))
            throw runtime_error("Missed a crossing just inside the segment");

        if (pip::lineIntersectLine(a, b, {0.0011, -1, 0}, {0.0011, 1, 0}, normal))
            throw runtime_error("Accepted a crossing outside the segment");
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

    test("Four turns at a shallow crossing", []
    {
        // The closest endpoint is about 1.399e-6 from the opposite line.
        const Point a{-11855784175.669178, -27424430214.402565, 0};
        const Point b{4921431824.330823, -2995266779.870114, 0};
        const Point c{14922487105.96276, 11567185893.611725, 0};
        const Point d{-1854728894.0372372, -12861977540.920889, 0};

        checkIntersection(a, b, c, d, {0, 0, 1}, true);

        for (const double z : {-1.0, 1.0})
        {
            const Point normal{0, 0, z};

            const auto left = z > 0.0 ? TurnDirection::Left : TurnDirection::Right;
            const auto right = z > 0.0 ? TurnDirection::Right : TurnDirection::Left;

            for (const double tolerance : {0.0, 1e-6})
            {
                if (pip::turnOnLine(a, b, normal, c, tolerance) != left ||
                    pip::turnOnLine(a, b, normal, d, tolerance) != right ||
                    pip::turnOnLine(c, d, normal, a, tolerance) != right ||
                    pip::turnOnLine(c, d, normal, b, tolerance) != left ||
                    pip::turnOnLine(d, c, normal, b, tolerance) != right)
                {
                    throw runtime_error("Reversing a segment or normal changed the crossing");
                }
            }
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

    test("Crossing between almost parallel segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        for (const double height : {10.0 * pip::epsilon, 0.25 * pip::epsilon})
        {
            const Point c{0, -height, 0}, d{100, height, 0};

            checkIntersection(a, b, c, d, normal, true);
            checkIntersection(a, b, {0, height, 0}, {100, 2 * height, 0}, normal, false);
        }
    });

    test("Shallow crossing in a tilted plane far from the origin", []
    {
        constexpr double x = 1'000'000.0;
        constexpr double h = 10.0 * pip::epsilon;
        const Point a{x, x, x}, b{x + 100, x, x + 100};
        const Point c{x, x - h, x}, d{x + 100, x + h, x + 100};
        const auto normal = pip::normalize(Point{-1, 0, 1});

        checkIntersection(a, b, c, d, normal, true);

        if (!pip::lineIntersectPolygon(Polygon{c, d}, a, b, normal, false, false, true))
            throw runtime_error("Missed a crossing on an open contour");
    });

    test("Shallow crossing in a large plane with a rounded unit normal", []
    {
        // All four points lie on z = 2x - y. Rounding the unit normal can move a point by more than epsilon.
        constexpr double x = 100'000'000'000.0;
        const Point a{}, b{x, x / 2, 1.5 * x};
        const Point c{x / 5, x / 10 + 1, 0.3 * x - 1};
        const Point d{0.8 * x, 0.4 * x - 1, 1.2 * x + 1};

        checkIntersection(a, b, c, d, pip::normalize(Point{-2, 1, 1}), true);
    });

    test("Endpoint contact and collinear segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        checkIntersection(a, b, a, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {50, 0, 0}, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {25, 0, 0}, {75, 0, 0}, normal, false);
        checkIntersection(a, b, {0, 1e-7, 0}, {100, 1e-7, 0}, normal, false);
        checkIntersection(a, b, a, a, normal, false);
        checkIntersection(a, b, {50, -1e-7, 0}, {50, 1e-7, 0}, normal, false);
    });

    test("Distance past a segment endpoint", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * pip::epsilon;
        constexpr double outside = 1.5 * pip::epsilon;

        checkIntersection(a, b, {-inside, -1, 0}, {-inside, 1, 0}, normal, true);
        checkIntersection(a, b, {-outside, -1, 0}, {-outside, 1, 0}, normal, false);
    });

    test("A projected crossing must respect the distance in 3D", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * pip::epsilon;
        constexpr double outside = 1.5 * pip::epsilon;

        checkIntersection(a, b, {50, -1, inside}, {50, 1, inside}, normal, true);
        checkIntersection(a, b, {50, -1, outside}, {50, 1, outside}, normal, false);
        checkIntersection(a, b, {0, -1e-5, outside}, {100, 1e-5, outside}, normal, false);

        // At the midpoint the gap is half the height of the last endpoint.
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 2 * pip::epsilon}, normal, true);
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 3 * pip::epsilon}, normal, false);
    });

    test("Short and nearly parallel segments", []
    {
        const Point a{0, 0, 0};
        const Point normal{0, 0, 1};

        if (!pip::lineIntersectLine(a, {0.001, 0, 0}, {0.0005, -0.001, 0}, {0.0005, 0.001, 0}, normal))
            throw runtime_error("Short perpendicular segments treated as parallel");

        const Point b{1000000, 0, 0};
        const Point c{0, -2.0 * pip::epsilon * b.x, 0};

        if (!pip::lineIntersectLine(a, b, c, {b.x, 10.0 * pip::epsilon, 0}, normal))
            throw runtime_error("Missed a shallow crossing");

        double t1 = 0.0, t2 = 0.0;

        if (pip::intersect(a, b, c, b, t1, t2))
            throw runtime_error("Parallel lines have no unique closest pair");

        // The intersection of the infinite lines lies beyond both segments.
        const Point shallow{b.x, 0.5 * pip::epsilon * b.x, 0};

        if (!pip::intersect(a, b, c, shallow, t1, t2) ||
            !pip::equal(t1, 4.0, 1e-12) || !pip::equal(t2, 4.0, 1e-12))
        {
            throw runtime_error("Lost the crossing of two nonparallel lines");
        }
    });

    test("Closest points across the polygon plane", []
    {
        const Point a{0, 0, 0}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * pip::epsilon;
        constexpr double outside = 1.5 * pip::epsilon;

        checkIntersection(a, b, {50, 0, -1}, {50, 0, 1}, normal, true);
        checkIntersection(a, b, {50, inside, -1}, {50, inside, 1}, normal, true);
        checkIntersection(a, b, {50, outside, -1}, {50, outside, 1}, normal, false);
    });

    test("Rounded directions must not create a crossing", []
    {
        for (const double k : {0x1p-19, 0x1p-23})
        {
            const double x = std::ldexp(k, 54), y = 0.75 * x;
            const Point a{-k, k, 0}, b{x, y, 0};
            const Point c{0, 3 * k, 0}, d{x - 2 * k, y, 0};

            checkIntersection(a, b, c, d, {0, 0, 1}, false);
            checkIntersection(a, b, {0, 0, 0}, d, {0, 0, 1}, true);
        }
    });

    test("Closest points at extreme scales", []
    {
        double t1 = 0.0, t2 = 0.0;

        for (const double scale : {1e-200, 1e200})
        {
            const pip::Vector u{scale, 0, 0}, v{0, scale, 0};
            const pip::Vector offset{0.5 * scale, -0.5 * scale, 0};

            if (!pip::closestPointParameters(offset, u, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
                throw runtime_error("The closest points should be at the midpoints");

            if (pip::closestPointParameters(offset, u, u, t1, t2))
                throw runtime_error("Parallel lines have no unique closest pair");
        }

        checkIntersection({}, {1e200, 0, 0}, {5e199, -5e199, 0}, {5e199, 5e199, 0}, {0, 0, 1}, true);

        if (pip::closestPointParameters({1e200, 0, 0}, {1e-200, 0, 0}, {0, 1, 0}, t1, t2))
            throw runtime_error("Accepted a parameter outside the range of double");
    });

    test("Closest points at a tiny nonzero angle", []
    {
        const Point a{}, u{1, 0, 0};
        const Point b{0, -1e-200, 0}, v{1, 2e-200, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!pip::intersect(a, u, b, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
            throw runtime_error("Squaring the cross product erased the intersection");
    });

    test("Parallelism with nearly equal products", []
    {
        constexpr double n = 134'217'728.0;
        const Point u{n, n + 1, 0}, v{n + 1, n + 2, 0};
        const Point offset{-1, -1, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!pip::intersect(Point{}, u, offset, v, t1, t2) || t1 != 1.0 || t2 != 1.0)
            throw runtime_error("The directions have a nonzero determinant");
    });

    test("Concave centroid at large coordinates", []
    {
        // Scaling the L by 14 puts its centroid exactly at (19, 19, 0) before translation.
        Polygon shape = {{0, 56, 0}, {14, 56, 0}, {14, 14, 0}, {56, 14, 0}, {56, 0, 0}, {0, 0, 0}};

        const Point offset{1000000, 1000000, 0};

        for (auto& p : shape)
            p = pip::add(p, offset);

        const Point expected{1000019, 1000019, 0};

        const auto normal = pip::normalPolygon(shape);

        for (size_t i = 0; i < shape.size(); ++i)
        {
            if (!pip::equal(pip::centroidPolygon(shape, normal), expected))
                throw runtime_error("Incorrect centroid at start vertex " + to_string(i));

            std::rotate(shape.begin(), shape.begin() + 1, shape.end());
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
