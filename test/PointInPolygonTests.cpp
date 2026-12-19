// Build from test with cl /std:c++17 /EHsc /O2 /fp:precise PointInPolygonTests.cpp
// Add --stress to run the six grid tests from test or the repository root.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <fstream>
#include <iostream>
#include <sstream>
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

static constexpr double pi = 3.14159265358979323846;

// Independent reference in a known projection. The grid avoids the boundary.
static bool insideByWinding(const Polygon& outline, const Point& p)
{
    int winding = 0;
    auto a = outline.back();

    for (const auto& b : outline)
    {
        const auto side = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);

        if (side == 0 && p.x >= std::min(a.x, b.x) && p.x <= std::max(a.x, b.x) &&
            p.y >= std::min(a.y, b.y) && p.y <= std::max(a.y, b.y))
        {
            throw runtime_error("A grid sample lies on the boundary");
        }

        if (a.y <= p.y && p.y < b.y && side > 0)
            ++winding;
        else if (b.y <= p.y && p.y < a.y && side < 0)
            --winding;

        a = b;
    }

    return winding != 0;
}

static void checkGrid(const Polygon& polygon, size_t columns, size_t rows, const Point& start,
                      const Point& across, const Point& up, size_t expectedInside)
{
    if (polygon.size() < 3)
        throw runtime_error("A test contour needs at least three points");

    // The gear lies in the YZ plane. All other fixtures have a nondegenerate XY projection.
    const bool vertical = across.x == 0 && up.x == 0;
    auto outline = polygon;

    if (vertical)
    {
        for (auto& vertex : outline)
            vertex.x = vertex.z;
    }

    const Polygon reversed(polygon.rbegin(), polygon.rend());
    size_t inside = 0;

    for (size_t row = 0; row < rows; ++row)
    {
        const auto v = static_cast<double>(row);

        for (size_t column = 0; column < columns; ++column)
        {
            const auto u = static_cast<double>(column);
            const Point p{start.x + u * across.x + v * up.x,
                          start.y + u * across.y + v * up.y,
                          start.z + u * across.z + v * up.z};

            const Point projected{vertical ? p.z : p.x, p.y, 0};
            const bool expected = insideByWinding(outline, projected);
            const bool hit = pip::pointInPolygon(polygon, p);

            if (hit != expected || pip::pointInPolygon(reversed, p) != expected)
                throw runtime_error("Mismatch at column " + to_string(column) + ", row " + to_string(row));

            if (hit)
                ++inside;
        }
    }

    if (inside != expectedInside)
        throw runtime_error("Expected " + to_string(expectedInside) + " inside, got " + to_string(inside));

    std::cout << "      " << inside << " inside, " << columns * rows - inside << " outside\n";
}

static Polygon falcon()
{
    std::ifstream input("falcon.obj");

    if (!input)
        input.open("test/falcon.obj");

    if (!input)
        throw runtime_error("Cannot open test/falcon.obj");

    Polygon vertices, polygon;
    vertices.reserve(174);
    polygon.reserve(88);

    string line;

    while (std::getline(input, line))
    {
        std::istringstream stream(line);
        string tag;
        stream >> tag;

        if (tag == "v")
        {
            Point p;

            if (!(stream >> p.x >> p.y >> p.z))
                throw runtime_error("Invalid falcon vertex");

            vertices.push_back(p);
        }
        else if (tag == "f")
        {
            size_t index;

            while (stream >> index)
                polygon.push_back(vertices.at(index - 1));

            if (!stream.eof())
                throw runtime_error("Invalid falcon face");

            break;
        }
    }

    if (polygon.size() != 88 || !pip::equal(polygon.front(), polygon.back(), 0.0))
        throw runtime_error("Expected a closed face with 87 distinct vertices");

    return polygon;
}

static Polygon snowflake()
{
    Polygon polygon{{243, 0, 0}, {0, 243, 0}, {0, 0, 243}};

    for (int level = 0; level < 5; ++level)
    {
        Polygon next;
        next.reserve(4 * polygon.size());

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            const auto& a = polygon[i];
            const auto& b = polygon[(i + 1) % polygon.size()];
            const Point d{(b.x - a.x) / 3, (b.y - a.y) / 3, (b.z - a.z) / 3};
            const Point first{a.x + d.x, a.y + d.y, a.z + d.z};

            // In the plane x + y + z = 243, (-d.z, -d.x, -d.y) turns d outwards by 60 degrees.
            next.push_back(a);
            next.push_back(first);
            next.emplace_back(first.x - d.z, first.y - d.x, first.z - d.y);
            next.emplace_back(b.x - d.x, b.y - d.y, b.z - d.z);
        }

        polygon.swap(next);
    }

    return polygon;
}

static Polygon spiral()
{
    constexpr size_t perTurn = 96;
    constexpr size_t segments = 8 * perTurn;
    Polygon polygon, inner;
    polygon.reserve(2 * (segments + 1));
    inner.reserve(segments + 1);

    for (size_t i = 0; i <= segments; ++i)
    {
        const double angle = 2 * pi * static_cast<double>(i % perTurn) / perTurn;
        const double r = 2 + static_cast<double>(i) / perTurn;
        const double x = std::cos(angle), y = std::sin(angle);

        polygon.emplace_back((r + 0.625) * x, (r + 0.625) * y, 0);
        inner.emplace_back(r * x, r * y, 0);
    }

    polygon.insert(polygon.end(), inner.rbegin(), inner.rend());
    return polygon;
}

static Polygon gear()
{
    Polygon polygon;
    polygon.reserve(256);

    for (int i = 0; i < 256; ++i)
    {
        const double angle = 2 * pi * i / 256;
        const double radius = i % 4 < 2 ? 120 : 90;
        polygon.emplace_back(5, radius * std::sin(angle), radius * std::cos(angle));
    }

    return polygon;
}

static Polygon maze()
{
    // Each wall leaves a passage three units wide at its far end.
    Polygon polygon{{0, 0, 0}};
    polygon.reserve(132);

    for (double x = 10; x < 330; x += 20)
        polygon.insert(polygon.end(), {{x - 2, 0, 0}, {x - 2, 97, 0}, {x + 2, 97, 0}, {x + 2, 0, 0}});

    polygon.insert(polygon.end(), {{330, 0, 0}, {330, 100, 0}});

    for (double x = 320; x > 0; x -= 20)
        polygon.insert(polygon.end(), {{x + 2, 100, 0}, {x + 2, 3, 0}, {x - 2, 3, 0}, {x - 2, 100, 0}});

    polygon.emplace_back(0, 100, 0);

    for (auto& p : polygon)
        p = {1'000'000 + p.x, -1'000'000 + p.y, 500'000 + p.x};

    return polygon;
}

static Polygon hilbertStrip()
{
    Polygon curve{{0, 0, 0}};

    for (double size = 1; size < 32; size *= 2)
    {
        // Turn the first and last quadrants so consecutive points stay one unit apart.
        Polygon next;
        next.reserve(4 * curve.size());

        for (const auto& p : curve)
            next.emplace_back(p.y, p.x, 0.0);

        for (const auto& p : curve)
            next.emplace_back(p.x, p.y + size, 0.0);

        for (const auto& p : curve)
            next.emplace_back(p.x + size, p.y + size, 0.0);

        for (const auto& p : curve)
            next.emplace_back(2 * size - 1 - p.y, size - 1 - p.x, 0.0);

        curve.swap(next);
    }

    // Follow the right edge out and back. Only bends and endpoints need vertices.
    constexpr double halfWidth = 0.375;
    Polygon polygon;
    polygon.reserve(2 * curve.size());

    for (int side = 0; side < 2; ++side)
    {
        for (size_t i = 0; i < curve.size(); ++i)
        {
            const auto& prev = curve[i == 0 ? i : i - 1];
            const auto& next = curve[i + 1 == curve.size() ? i : i + 1];

            const double dx = next.x - prev.x;
            const double dy = next.y - prev.y;

            if (std::abs(dx) == 2 || std::abs(dy) == 2)
                continue;

            polygon.emplace_back(curve[i].x + halfWidth * dy, curve[i].y - halfWidth * dx, 0.0);
        }

        std::reverse(curve.begin(), curve.end());
    }

    return polygon;
}

int main(int argc, char* argv[])
{
    if (argc > 1 && (argc != 2 || string(argv[1]) != "--stress"))
    {
        std::cerr << "Usage: PointInPolygonTests [--stress]\n";
        return 1;
    }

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

    test("Three crossings through a U and two through the gap", []
    {
        Polygon polygon{{0, 0, 0}, {8, 0, 8}, {8, 6, 8}, {6, 6, 6},
                        {6, 2, 6}, {2, 2, 2}, {2, 6, 2}, {0, 6, 0}};

        for (int winding = 0; winding < 2; ++winding)
        {
            if (!pip::pointInPolygon(polygon, Point{1, 4, 1}) || pip::pointInPolygon(polygon, Point{4, 4, 4}))
                throw runtime_error("The material and the gap must give different answers");

            std::reverse(polygon.begin(), polygon.end());
        }
    });

    if (argc == 2)
    {
        test("Falcon outline", []
        {
            const auto polygon = falcon();
            const Point start{-6.90625, -2.40625, polygon.front().z};
            checkGrid(polygon, 450, 400, start, {0.1875, 0, 0}, {0, 0.1875, 0}, 53'257);
        });

        test("Koch snowflake on an inclined plane", []
        {
            // The grid directions are perpendicular and both stay in x + y + z = 243.
            checkGrid(snowflake(), 168, 168, {39.1875, 290.5625, -86.75}, {1.5, -1.5, 0}, {-1, -1, 2}, 15'388);
        });

        test("Hilbert strip", []
        {
            checkGrid(hilbertStrip(), 256, 256, {-0.4375, -0.4375, 0}, {0.125, 0, 0}, {0, 0.125, 0}, 49'104);
        });

        test("Eight turns of a spiral", []
        {
            checkGrid(spiral(), 176, 176, {-10.9375, -10.9375, 0}, {0.125, 0, 0}, {0, 0.125, 0}, 12'687);
        });

        test("Gear with 64 teeth in the YZ plane", []
        {
            checkGrid(gear(), 256, 256, {5, -127.5, -127.5}, {0, 0, 1}, {0, 1, 0}, 34'616);
        });

        test("Maze with 32 walls far from the origin", []
        {
            checkGrid(maze(), 330, 100, {1'000'000.5, -999'999.5, 500'000.5}, {1, 0, 1}, {0, 1, 0}, 20'584);
        });
    }

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
