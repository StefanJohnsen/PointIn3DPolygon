#pragma once

/*
  PointInPolygon.h

  C++17 header for testing whether a point lies inside a planar 3D polygon.

  Copyright (c) 2024 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com
  GitHub: https://github.com/StefanJohnsen

  This software is released under the MIT License.

  The turn and area calculations use expansion arithmetic adapted from Jonathan Richard
  Shewchuk's public-domain predicates.c (1996), the code for his paper Adaptive Precision
  Floating-Point Arithmetic (1997). See https://www.cs.cmu.edu/~quake/robust.html
 */

#ifndef POINT_IN_POLYGON
#define POINT_IN_POLYGON

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <limits>
#include <utility>

#ifndef PIP_EPSILON
#define PIP_EPSILON 1e-6
#endif

namespace pip
{
    static constexpr double epsilon = PIP_EPSILON;
    static constexpr double epsilon2 = epsilon * epsilon;
    static constexpr double epsilon4 = epsilon2 * epsilon2;

    static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

    using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

    struct Point
    {
        Point() = default;

        Point(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        // Convert to double before subtracting. A difference of two floats can need more digits than a float holds.
        template <typename T>
        explicit Point(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
    };

    // A vector is the move from one point to another. Both hold three coordinates and share one type.
    using Vector = Point;

    // Calculations use double. Return the result in the caller's point type.
    template <typename T>
    T convert(const Vector& v)
    {
        return {static_cast<decltype(T::x)>(v.x), static_cast<decltype(T::y)>(v.y), static_cast<decltype(T::z)>(v.z)};
    }

    inline bool equal(double a, double b, double tolerance)
    {
        return std::fabs(a - b) <= tolerance;
    }

    inline bool equal(double a, double b)
    {
        return pip::equal(a, b, epsilon);
    }

    inline bool zero(double d)
    {
        return pip::equal(d, 0.0);
    }

    inline bool unit(double d)
    {
        return pip::equal(d, 1.0);
    }

    inline double magnitude2(double x, double y, double z)
    {
        return x * x + y * y + z * z;
    }

    // std::hypot is slow. It is only used when the square is too large or too small for a double.
    inline double magnitude(double x, double y, double z)
    {
        const double squared = pip::magnitude2(x, y, z);

        if (std::isnormal(squared))
            return std::sqrt(squared);

        return std::hypot(x, y, z);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q, double tolerance)
    {
        if (!pip::equal(p.x, q.x, tolerance))
            return false;

        if (!pip::equal(p.y, q.y, tolerance))
            return false;

        return pip::equal(p.z, q.z, tolerance);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q)
    {
        return pip::equal(p, q, epsilon);
    }

    template <typename T = Point>
    bool zero(const T& p, double tolerance)
    {
        if (!pip::equal(p.x, 0.0, tolerance))
            return false;

        if (!pip::equal(p.y, 0.0, tolerance))
            return false;

        return pip::equal(p.z, 0.0, tolerance);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool zero(const T& p)
    {
        return pip::zero(p, epsilon);
    }

    // The operators take Point and Vector. Convert another point type with Vector(p) first.
    inline Vector operator+(const Point& a, const Point& b) noexcept
    {
        return {a.x + b.x, a.y + b.y, a.z + b.z};
    }

    inline Vector operator-(const Point& a, const Point& b) noexcept
    {
        return {a.x - b.x, a.y - b.y, a.z - b.z};
    }

    inline Vector& operator+=(Vector& a, const Point& b) noexcept
    {
        a.x += b.x;
        a.y += b.y;
        a.z += b.z;

        return a;
    }

    inline Vector& operator-=(Vector& a, const Point& b) noexcept
    {
        a.x -= b.x;
        a.y -= b.y;
        a.z -= b.z;

        return a;
    }

    inline Point operator*(const Point& p, const double scalar) noexcept
    {
        return {p.x * scalar, p.y * scalar, p.z * scalar};
    }

    inline Point operator/(const Point& p, const double scalar)
    {
        if (scalar == 0.0)
            throw std::runtime_error("Division by zero is not allowed.");

        return {p.x / scalar, p.y / scalar, p.z / scalar};
    }

    template <typename T = Point>
    double magnitude(const T& u)
    {
        return pip::magnitude(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double magnitude2(const T& u)
    {
        return pip::magnitude2(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double distance2(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - static_cast<double>(q.x);
        const double y = static_cast<double>(p.y) - static_cast<double>(q.y);
        const double z = static_cast<double>(p.z) - static_cast<double>(q.z);

        return pip::magnitude2(x, y, z);
    }

    template <typename T = Point>
    double distance(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - static_cast<double>(q.x);
        const double y = static_cast<double>(p.y) - static_cast<double>(q.y);
        const double z = static_cast<double>(p.z) - static_cast<double>(q.z);

        return pip::magnitude(x, y, z);
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        double x = p.x;
        double y = p.y;
        double z = p.z;

        double squared = pip::magnitude2(x, y, z);

        // The square of the length can be too large or too small for a double.
        // Scale the vector first. The direction stays the same.
        if (!std::isnormal(squared))
        {
            const double scale = (std::max)({std::abs(x), std::abs(y), std::abs(z)});

            if (scale == 0.0)
                return p;

            x /= scale;
            y /= scale;
            z /= scale;

            squared = pip::magnitude2(x, y, z);
        }

        const auto invLength = 1.0 / std::sqrt(squared);

        return pip::convert<T>(Vector{x * invLength, y * invLength, z * invLength});
    }

    template <typename T = Point>
    double dot(const T& u, const T& v)
    {
        const auto dx = static_cast<double>(u.x) * static_cast<double>(v.x);
        const auto dy = static_cast<double>(u.y) * static_cast<double>(v.y);
        const auto dz = static_cast<double>(u.z) * static_cast<double>(v.z);

        return dx + dy + dz;
    }

    template <typename T = Point>
    T cross(const T& u, const T& v)
    {
        const Vector a(u), b(v);

        return pip::convert<T>(Vector{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x});
    }

    // Where a point lies relative to a direction, seen with the normal pointing at the viewer.
    enum class TurnDirection : int8_t
    {
        Right = 1,
        Left = -1,
        NoTurn = 0
    };

    // An exact number, kept as a sum of doubles. The last term is almost the whole value.
    // The terms before it hold what rounding took away, so nothing is lost.
    //
    // C++17 adaptation of Two_Sum and grow_expansion_zeroelim from Jonathan Richard Shewchuk's
    // public-domain predicates.c (1996). Components are ordered from least to most significant.
    // https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c
    // Requires round-to-nearest arithmetic without reassociation (no fast-math).
    class Expansion
    {
    public:
        explicit Expansion(double value = 0.0)
        {
            add(value);
        }

        // The exact difference a - b, scaled by 2^exponent.
        Expansion(double a, double b, int exponent)
        {
            if (a == b)
                return;

            add(std::scalbn(a, exponent));
            add(-std::scalbn(b, exponent));
        }

        // The power of two that brings the largest coordinate to between 0.5 and 1.
        // Scaling by it keeps products and squares in range.
        template <typename T>
        static int shift(const T& first, const T& last, double distance = 0.0)
        {
            const auto extent = [](double x, double y)
            {
                return x == y ? 0.0 : (std::max)(std::abs(x), std::abs(y));
            };

            int exponent = 0;
            std::frexp((std::max)({extent(first.x, last.x), extent(first.y, last.y),
                                   extent(first.z, last.z), distance}), &exponent);

            return -exponent;
        }

        // The largest term. It has the same sign as the whole number.
        double leading() const
        {
            return terms.empty() ? 0.0 : terms.back();
        }

        // The number as one double, rounded.
        double value() const
        {
            double sum = 0.0;

            for (const double term : terms)
                sum += term;

            return sum;
        }

        friend Expansion operator+(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(value);

            return a;
        }

        friend Expansion operator-(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(-value);

            return a;
        }

        // A fused multiply-add recovers the part lost when the product was rounded.
        void addProduct(double x, double y)
        {
            const double product = x * y;
            add(std::fma(x, y, -product));
            add(product);
        }

        friend Expansion operator*(const Expansion& a, const Expansion& b)
        {
            Expansion result;

            for (const double x : a.terms)
            {
                for (const double y : b.terms)
                    result.addProduct(x, y);
            }

            return result;
        }

    private:
        // Add one double. Each step stores the rounding error of the sum as a term of its own.
        void add(double value)
        {
            if (value == 0.0)
                return;

            size_t count = 0;

            for (const double term : terms)
            {
                const double sum = value + term;
                const double part = sum - value;
                const double error = (value - (sum - part)) + (term - part);

                if (error != 0.0)
                    terms[count++] = error;

                value = sum;
            }

            terms.resize(count);

            if (value != 0.0)
                terms.push_back(value);
        }

        std::vector<double> terms;
    };

    // A vector of expansions. Its cross and dot products are exact.
    struct ExactVector
    {
        ExactVector(Expansion x, Expansion y, Expansion z) : x(std::move(x)), y(std::move(y)), z(std::move(z))
        {
        }

        template <typename T>
        explicit ExactVector(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        // The difference a - b, scaled by a power of two.
        template <typename T>
        static ExactVector difference(const T& a, const T& b, int exponent)
        {
            return {Expansion(a.x, b.x, exponent), Expansion(a.y, b.y, exponent), Expansion(a.z, b.z, exponent)};
        }

        Expansion x, y, z;
    };

    inline ExactVector cross(const ExactVector& u, const ExactVector& v)
    {
        return {u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x};
    }

    inline Expansion dot(const ExactVector& u, const ExactVector& v)
    {
        return u.x * v.x + u.y * v.y + u.z * v.z;
    }

    // The exact version of turnVectors. It calculates ((q - p) x (b - a)) . n from the original
    // coordinates without any rounding, and compares squared distances, so no square root is needed.
    template <typename T>
    TurnDirection exactTurn(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        // The tolerance is a distance, so it gets the same scale as q - p.
        const int su = Expansion::shift(a, b);
        const int sv = Expansion::shift(p, q, tolerance);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(q, p, sv);

        const auto side = pip::dot(pip::cross(v, u), ExactVector(n));

        if (side.leading() == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.0)
        {
            const Expansion distance(std::scalbn(tolerance, sv));
            const auto length2 = pip::dot(u, u);

            if ((side * side - distance * distance * length2).leading() <= 0.0)
                return TurnDirection::NoTurn;
        }

        return side.leading() > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

    // ((q - p) x (b - a)) . n in double, with the sum of the sizes of its terms before they cancel.
    struct SideEstimate
    {
        double value;
        double size;
    };

    // u is b - a and v is q - p.
    template <typename T>
    SideEstimate estimateSide(const Vector& u, const Vector& v, const T& n)
    {
        const double yz = v.y * u.z, zy = v.z * u.y;
        const double zx = v.z * u.x, xz = v.x * u.z;
        const double xy = v.x * u.y, yx = v.y * u.x;

        const double value = (yz - zy) * n.x + (zx - xz) * n.y + (xy - yx) * n.z;

        const double size = (std::abs(yz) + std::abs(zy)) * std::abs(n.x) +
                            (std::abs(zx) + std::abs(xz)) * std::abs(n.y) +
                            (std::abs(xy) + std::abs(yx)) * std::abs(n.z);

        return {value, size};
    }

    // Does the direction from p to q point to the right or to the left of the direction from a to b?
    // A fast calculation in double answers first. If rounding could change the answer, exactTurn decides.
    template <typename T>
    TurnDirection turnVectors(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        const auto u = Vector(b) - Vector(a);
        const auto v = Vector(q) - Vector(p);

        if (pip::zero(u, 0.0) || pip::zero(v, 0.0))
            return TurnDirection::NoTurn;

        const auto side = pip::estimateSide(u, v, n);

        const double length2 = pip::magnitude2(u);

        // The squared length is too small to be precise. Let the exact calculation decide.
        if (tolerance > 0.0 && length2 < (std::numeric_limits<double>::min)())
            return pip::exactTurn(a, b, p, q, n, tolerance);

        const double limit = tolerance > 0.0 ? tolerance * std::sqrt(length2) : 0.0;

        // The largest rounding error that the side value can have, measured from the sizes of the terms
        // before they cancel. The longest term uses two subtractions, two products and three sums. The
        // factor 16 also leaves room for rounding in this limit and in the distance comparison.
        constexpr double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
        const double error = roundoff * (side.size + limit) + (std::numeric_limits<double>::min)();

        if (std::abs(side.value) > limit + error)
            return side.value > 0.0 ? TurnDirection::Right : TurnDirection::Left;

        if (std::abs(side.value) < limit - error)
            return TurnDirection::NoTurn;

        return pip::exactTurn(a, b, p, q, n, tolerance);
    }

    // Tells which side of the line through p with direction u the point q lies on.
    // Use a unit normal for distance tolerances. Zero tolerance tests the sign alone.
    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, double tolerance = epsilon)
    {
        return pip::turnVectors(T{0.0, 0.0, 0.0}, u, p, q, n, tolerance);
    }

    // Tells which side of the line from a to b the point q lies on. It takes both endpoints,
    // not the direction b - a, so that the exact calculation can start from the original coordinates.
    template <typename T = Point>
    TurnDirection turnOnLine(const T& a, const T& b, const T& n, const T& q, double tolerance = epsilon)
    {
        return pip::turnVectors(a, b, a, q, n, tolerance);
    }

    // The number of vertices, not counting a last vertex that repeats the first.
    template <typename T = Point>
    size_t sizePolygon(const std::vector<T>& polygon)
    {
        const auto n = polygon.size();

        if (n < 2)
            return 0;

        return pip::equal(polygon.front(), polygon.back()) ? n - 1 : n;
    }

    inline size_t nextIndex(const size_t n, const size_t index)
    {
        const auto i = index < n ? index : index % n;

        return i + 1 == n ? 0 : i + 1;
    }

    template <typename T = Point>
    void makeOpenPolygon(std::vector<T>& polygon)
    {
        if (!polygon.empty() && pip::equal(polygon.front(), polygon.back()))
            polygon.pop_back();
    }

    inline void makeOpenPolygon(std::vector<uint32_t>& polygon)
    {
        if (!polygon.empty() && polygon.front() == polygon.back())
            polygon.pop_back();
    }

    // Use the first triangle with enough area to define a normal.
    template <typename T = Point>
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {0.0, 0.0, 0.0})
    {
        const auto n = polygon.size();

        if (n < 3)
            return {0.0, 0.0, 1.0};

        const Vector p0(polygon[0]);

        for (size_t i = 1; i < n; ++i)
        {
            const Vector p1(polygon[i]);
            const auto u = p1 - p0;

            if (pip::magnitude2(u) <= epsilon2)
                continue;

            for (size_t j = i + 1; j < n; ++j)
            {
                const auto v = Vector(polygon[j]) - p1;

                if (pip::magnitude2(v) <= epsilon2)
                    continue;

                const auto normal = pip::cross(v, u);

                if (pip::dot(normal, normal) > epsilon4)
                {
                    // A triangle in a concave polygon can have the opposite winding.
                    const auto direction = pip::normalize(normal);
                    const auto facing = pip::dot(direction, Vector(area)) < 0.0 ? direction * -1.0 : direction;

                    return pip::convert<T>(facing);
                }
            }
        }

        return {0.0, 0.0, 1.0};
    }

    // The cross product (b - a) x (c - a) from the original coordinates. Nothing is rounded before
    // the final result is turned into doubles.
    inline Point preciseTriangleArea(const Point& a, const Point& b, const Point& c)
    {
        // Scale each edge up as far as is safe, so that small components are not lost when the edges
        // differ much in size. The 2 leaves room: a difference can be twice its largest coordinate,
        // and the cross product subtracts two such products.
        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int su = target + Expansion::shift(a, b);
        const int sv = target + Expansion::shift(a, c);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(c, a, sv);

        const auto area = pip::cross(u, v);

        const auto x = area.x.value();
        const auto y = area.y.value();
        const auto z = area.z.value();

        return {std::scalbn(x, -su - sv), std::scalbn(y, -su - sv), std::scalbn(z, -su - sv)};
    }

    // The cross product of the edges from p0. It points along the normal, and its length is twice the area.
    template <typename T = Point>
    T triangleAreaVector(const T& p0, const T& p1, const T& p2)
    {
        const Vector a(p0), b(p1), c(p2);

        const auto u = b - a;
        const auto v = c - a;

        auto area = pip::cross(u, v);

        // Nearly parallel edges amplify roundoff. This bound only selects the more precise calculation.
        constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
        const double area2 = pip::magnitude2(area);
        const double limit = margin * (pip::magnitude2(u) * pip::magnitude2(v));
        const bool reliable = area2 > limit && std::isfinite(area2) && limit >= (std::numeric_limits<double>::min)();

        if (!reliable)
            area = pip::preciseTriangleArea(a, b, c);

        return pip::convert<T>(area);
    }

    // Twice the area of the polygon seen along one axis, from the original coordinates. x and y name
    // the two other coordinates. All products go into one expansion, so nothing is lost when they cancel.
    template <typename T, typename X, typename Y>
    double precisePolygonArea(const std::vector<T>& polygon, size_t n, X x, Y y)
    {
        double maxX = 0.0, maxY = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            maxX = (std::max)(maxX, std::abs(static_cast<double>(polygon[i].*x)));
            maxY = (std::max)(maxY, std::abs(static_cast<double>(polygon[i].*y)));
        }

        // Scale the two axes independently, leaving room for the sum of 2 * n products.
        int bits = 0;
        std::frexp(static_cast<double>(n), &bits);
        const int target = (std::numeric_limits<double>::max_exponent - bits - 2) / 2;

        const auto shift = [target](double largest)
        {
            int exponent = 0;
            std::frexp(largest, &exponent);
            return (std::min)(target - exponent, std::numeric_limits<double>::max_exponent - 1);
        };

        const int sx = shift(maxX), sy = shift(maxY);
        const double scaleX = std::scalbn(1.0, sx), scaleY = std::scalbn(1.0, sy);

        double px = (polygon[n - 1].*x) * scaleX;
        double py = (polygon[n - 1].*y) * scaleY;

        Expansion area;

        for (size_t i = 0; i < n; ++i)
        {
            const double qx = (polygon[i].*x) * scaleX;
            const double qy = (polygon[i].*y) * scaleY;

            area.addProduct(qx, py);
            area.addProduct(-px, qy);

            px = qx;
            py = qy;
        }

        return std::scalbn(area.value(), -sx - sy);
    }

    // True when rounding could have changed the sign or the size of one Newell sum. x and y are the
    // extents along the two other axes, and factor is the error bound relative to their product.
    inline bool areaUncertain(double area, double x, double y, double factor)
    {
        if (x == 0.0 || y == 0.0)
            return area != 0.0;

        const double error = factor * (x * y);
        return !std::isnormal(area) || std::abs(area) <= error;
    }

    // A vector along the polygon's normal. Its length is twice the area.
    // Sum Newell's terms relative to the first vertex to preserve small faces far from the origin.
    template <typename T = Point>
    T polygonAreaVector(const std::vector<T>& polygon)
    {
        const auto n = pip::sizePolygon(polygon);

        if (n < 3)
            return {0.0, 0.0, 0.0};

        // Polygon normals follow the clockwise winding convention.
        if (n == 3)
        {
            const Vector a(polygon[0]), b(polygon[1]), c(polygon[2]);
            const auto area = pip::triangleAreaVector(a, b, c) * -1.0;

            return {static_cast<decltype(T::x)>(area.x), static_cast<decltype(T::y)>(area.y),
                    static_cast<decltype(T::z)>(area.z)};
        }

        const Vector origin(polygon.front());
        Point previous{}, extent{};

        double ax = 0.0, ay = 0.0, az = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            const auto next = Vector(polygon[pip::nextIndex(n, i)]) - origin;

            extent.x = (std::max)(extent.x, std::abs(next.x));
            extent.y = (std::max)(extent.y, std::abs(next.y));
            extent.z = (std::max)(extent.z, std::abs(next.z));

            ax += (next.y - previous.y) * (next.z + previous.z);
            ay += (next.z - previous.z) * (next.x + previous.x);
            az += (next.x - previous.x) * (next.y + previous.y);

            previous = next;
        }

        // Each Newell term is bounded by four times the product of the two extents.
        // Allow for rounding the offsets, forming the term and summing n terms.
        const double count = static_cast<double>(n);
        const double factor = 4.0 * count * (count + 8.0) * std::numeric_limits<double>::epsilon();

        if (pip::areaUncertain(ax, extent.y, extent.z, factor))
            ax = pip::precisePolygonArea(polygon, n, &T::y, &T::z);

        if (pip::areaUncertain(ay, extent.z, extent.x, factor))
            ay = pip::precisePolygonArea(polygon, n, &T::z, &T::x);

        if (pip::areaUncertain(az, extent.x, extent.y, factor))
            az = pip::precisePolygonArea(polygon, n, &T::x, &T::y);

        return {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                static_cast<decltype(T::z)>(az)};
    }

    // The unit normal of the polygon, or (0, 0, 1) when the polygon has no area to take it from.
    template <typename T = Point>
    T normalPolygon(const std::vector<T>& polygon)
    {
        const auto area = pip::polygonAreaVector(polygon);

        if (pip::dot(area, area) <= epsilon4)
        {
            // Three points on one line have no normal. A new cross product in double could invent one from rounding.
            if (pip::zero(area, 0.0) && pip::sizePolygon(polygon) == 3)
                return {0.0, 0.0, 1.0};

            return pip::fastApproxNormalPolygon(polygon, area);
        }

        return pip::normalize(area);
    }

    // A vector at right angles to the normal.
    template <typename T = Point>
    T orthogonal(const T& normal)
    {
        const T x = {1.0, 0.0, 0.0};
        const T y = {0.0, 1.0, 0.0};

        if (normal.x == 0.0 && normal.y == 0.0)
            return x;

        return std::abs(normal.x) < std::abs(normal.y) ? pip::cross(normal, x) : pip::cross(normal, y);
    }

    // Our Newell sum points along the supplied normal for clockwise winding.
    template <typename T = Point>
    bool clockwiseOriented(const std::vector<T>& polygon, const T& normal)
    {
        return pip::dot(pip::polygonAreaVector(polygon), normal) > 0.0;
    }

    template <typename T = Point>
    void makeClockwiseOrientation(std::vector<T>& polygon, const T& normal)
    {
        if (pip::dot(pip::polygonAreaVector(polygon), normal) < 0.0)
            std::reverse(polygon.begin(), polygon.end());
    }

    //-------------------------------------------------------------------------------------------------------

    // Tests whether point q lies inside the sector at p that is swept from vector u to vector v.
    template <typename T = Point>
    bool pointInSector(const T& p, const T& u, const T& v, const T& q, const T& normal)
    {
        const auto insideU = pip::turn(p, u, normal, q) != TurnDirection::Right;
        const auto insideV = pip::turn(p, v, normal, q) != TurnDirection::Left;

        if (insideU == insideV)
            return insideU;

        // The point passed only one of the two tests. Then it is inside only if the sector is wider
        // than half a turn. That is tested by sign alone, without a tolerance.
        return pip::turn(T{0.0, 0.0, 0.0}, u, normal, v, 0.0) == TurnDirection::Right;
    }

    // Compare the projections of two segments (a to b and c to d) on one coordinate axis.
    // Each projection may extend by epsilon toward the other, so the gap must exceed 2 * epsilon.
    // A true result on any axis rules out an intersection. A false result is inconclusive.
    inline bool separated(double a, double b, double c, double d)
    {
        return (std::min)(a, b) - (std::max)(c, d) > 2.0 * epsilon ||
               (std::min)(c, d) - (std::max)(a, b) > 2.0 * epsilon;
    }

    // Scale extreme vectors by powers of two before taking cross products.
    inline int scaleDirection(Vector& v)
    {
        if (std::isnormal(pip::magnitude2(v)) || pip::zero(v, 0.0))
            return 0;

        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int shift = Expansion::shift(Vector{}, v);
        const int power = shift < 0 ? shift + target : shift;

        v.x = std::scalbn(v.x, power);
        v.y = std::scalbn(v.y, power);
        v.z = std::scalbn(v.z, power);

        return power;
    }

    // Given offset = p2 - p1, find t1 and t2 that minimize the distance between
    // p1 + t1 * u and p2 + t2 * v. Both lines are infinite, so t1 and t2 may lie outside [0, 1].
    // Parallel lines have no unique closest pair. A true result may describe skew lines.
    // The optional unit normal is perpendicular to both directions.
    inline bool closestPointParameters(Vector offset, Vector u, Vector v, double& t1, double& t2,
                                       Vector* plane = nullptr)
    {
        const int shift = pip::scaleDirection(offset);
        const int du = pip::scaleDirection(u) - shift;
        const int dv = pip::scaleDirection(v) - shift;

        const auto n = pip::triangleAreaVector(Vector{}, u, v);

        if (pip::zero(n, 0.0))
            return false;

        // Project onto a unit normal so a small nonzero cross product is never squared here.
        const auto normal = pip::normalize(n);
        const auto denom = pip::dot(n, normal);

        const double first = pip::dot(pip::triangleAreaVector(Vector{}, offset, v), normal) / denom;
        const double second = pip::dot(pip::triangleAreaVector(Vector{}, offset, u), normal) / denom;

        t1 = du == 0 ? first : std::scalbn(first, du);
        t2 = dv == 0 ? second : std::scalbn(second, dv);

        if (!std::isfinite(t1) || !std::isfinite(t2))
        {
            t1 = t2 = 0.0;
            return false;
        }

        if (plane)
            *plane = normal;

        return true;
    }

    // Finds the closest points on two lines, p1 + t1 * v1 and p2 + t2 * v2.
    // False when a direction is too short or the lines are parallel.
    template <typename T = Point>
    bool intersect(const T& p1, const T& v1, const T& p2, const T& v2, double& t1, double& t2)
    {
        t1 = t2 = 0.0;

        const Vector u(v1);
        const Vector v(v2);

        const auto uu = pip::dot(u, u);
        const auto vv = pip::dot(v, v);

        if (uu <= epsilon2 || vv <= epsilon2)
            return false;

        const auto offset = Vector(p2) - Vector(p1);
        return pip::closestPointParameters(offset, u, v, t1, t2);
    }

    // At a projected crossing the gap along the normal is
    // |(c - a) . (u x v)| / |unit(normal) . (u x v)|. Compare before division.
    inline bool crossingWithinTolerance(const Vector& a, const Vector& b, const Vector& c, const Vector& d,
                                        const Vector& normal)
    {
        const int su = Expansion::shift(a, b);
        const int sv = Expansion::shift(c, d);
        const int sw = Expansion::shift(a, c, epsilon);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(d, c, sv);
        const auto w = ExactVector::difference(c, a, sw);

        const auto perpendicular = pip::cross(u, v);
        const auto gap = pip::dot(w, perpendicular);

        if (gap.leading() == 0.0)
            return true;

        const ExactVector n(normal);
        const auto projection = pip::dot(n, perpendicular);
        const auto length2 = pip::dot(n, n);

        const Expansion distance(std::scalbn(epsilon, sw));
        const auto limit = distance * projection;
        return (gap * gap * length2 - limit * limit).leading() <= 0.0;
    }

    // Test the original endpoints before accepting a crossing computed from rounded directions.
    inline bool crossesLine(const Vector& a, const Vector& b, const Vector& c, const Vector& d, const Vector& normal)
    {
        const auto start = pip::turnOnLine(a, b, normal, c, 0.0);
        const auto end = pip::turnOnLine(a, b, normal, d, 0.0);

        if (start != end)
            return true;

        if (start == TurnDirection::NoTurn)
            return false;

        // Both endpoints are on the same side. Accept when the segment, extended by at most epsilon, reaches the line.
        const auto first = std::abs(pip::dot(pip::triangleAreaVector(a, b, c), normal));
        const auto last = std::abs(pip::dot(pip::triangleAreaVector(a, b, d), normal));

        if (first == last)
            return false;

        const auto ratio = (std::min)(first, last) / (std::max)(first, last);
        return ratio <= epsilon / (pip::magnitude(d - c) + epsilon);
    }

    // True when the line parameter t lies on the segment, or beyond its end by at most epsilon.
    // v is the vector of the segment.
    inline bool onSegment(double t, const Vector& v)
    {
        if (t >= 0.0 && t <= 1.0)
            return true;

        // Convert the excess fraction to a distance along the segment.
        const auto excess = t < 0.0 ? t : t - 1.0;
        return excess * excess * pip::dot(v, v) <= epsilon2;
    }

    // True when the closest points of two lines, at v1 * t1 and offset + v2 * t2, are within epsilon of each other.
    inline bool closestPointsMeet(const Vector& v1, const Vector& v2, const Vector& offset, double t1, double t2)
    {
        const auto dx = v1.x * t1 - v2.x * t2 - offset.x;
        const auto dy = v1.y * t1 - v2.y * t2 - offset.y;
        const auto dz = v1.z * t1 - v2.z * t2 - offset.z;

        return pip::magnitude2(dx, dy, dz) <= epsilon2;
    }

    // Nearly parallel segments can cross even when the line parameters are unreliable.
    // Compare signs without a distance tolerance so a shallow crossing survives.
    template <typename T>
    bool crossesWithoutParameters(const T& l1, const T& l2, const T& s1, const T& s2, const T& normal)
    {
        const auto straddles = [&normal](const T& p, const T& q, const T& r, const T& s)
        {
            return pip::turnOnLine(p, q, normal, r, 0.0) != pip::turnOnLine(p, q, normal, s, 0.0);
        };

        if (!straddles(l1, l2, s1, s2) || !straddles(s1, s2, l1, l2))
            return false;

        return pip::crossingWithinTolerance(Vector(l1), Vector(l2), Vector(s1), Vector(s2), Vector(normal));
    }

    // Tests whether the segments from l1 to l2 and from s1 to s2 cross each other, within epsilon.
    template <typename T = Point>
    bool lineIntersectLine(const T& l1, const T& l2, const T& s1, const T& s2, const T& normal)
    {
        if (pip::separated(l1.x, l2.x, s1.x, s2.x) || pip::separated(l1.y, l2.y, s1.y, s2.y) ||
            pip::separated(l1.z, l2.z, s1.z, s2.z))
        {
            return false;
        }

        const Vector a(l1), b(l2);
        const Vector c(s1), d(s2);

        const auto v1 = b - a;
        const auto v2 = d - c;

        if (pip::magnitude2(v1) <= epsilon2 || pip::magnitude2(v2) <= epsilon2)
            return false;

        const auto offset = c - a;
        double t1 = 0.0, t2 = 0.0;
        Vector plane;

        if (pip::closestPointParameters(offset, v1, v2, t1, t2, &plane) &&
            pip::onSegment(t1, v1) && pip::onSegment(t2, v2) &&
            pip::closestPointsMeet(v1, v2, offset, t1, t2))
        {
            return pip::crossesLine(a, b, c, d, plane) && pip::crossesLine(c, d, a, b, plane);
        }

        return pip::crossesWithoutParameters(l1, l2, s1, s2, normal);
    }

    // True when p lies within epsilon of the segment from l1 to l2.
    template <typename T = Point>
    bool pointOnLine(const T& p, const T& l1, const T& l2)
    {
        if (pip::separated(l1.x, l2.x, p.x, p.x) || pip::separated(l1.y, l2.y, p.y, p.y) ||
            pip::separated(l1.z, l2.z, p.z, p.z))
        {
            return false;
        }

        const Vector a(l1), b(l2), point(p);

        const auto u = b - a;
        const auto v = point - a;

        // Before the start or past the end, p is measured against that endpoint. Testing from each
        // endpoint avoids a projection that rounding could move from inside the segment to its end.
        if (pip::dot(v, u) <= 0.0)
            return pip::dot(v, v) <= epsilon2;

        const auto w = point - b;

        if (pip::dot(w, u) >= 0.0)
            return pip::dot(w, w) <= epsilon2;

        // Between the endpoints, the distance to the line is the area divided by the length.
        const auto area = pip::triangleAreaVector(a, b, point);
        return pip::magnitude(area) <= epsilon * pip::magnitude(u);
    }

    // True when the segment from l1 to l2 crosses or touches an edge of the polygon.
    // An endpoint that is a vertex of the polygon is marked with l1BelongsToPolygon or
    // l2BelongsToPolygon, so that its own two edges are skipped.
    // An open polygon has no edge from the last vertex back to the first.
    template <typename P = Point>
    bool lineIntersectPolygon(const std::vector<P>& polygon, const P& l1, const P& l2, const P& normal,
                              const bool l1BelongsToPolygon = false, const bool l2BelongsToPolygon = false,
                              const bool open = false)
    {
        const auto n = polygon.size();

        if (n < 2)
            return false;

        const auto end = open ? n - 1 : n;

        for (size_t i = 0; i < end; ++i)
        {
            const auto& s1 = polygon[i];
            const auto& s2 = polygon[pip::nextIndex(n, i)];

            if (pip::equal(s1, s2))
                continue;

            if (l1BelongsToPolygon && (pip::equal(l1, s1) || pip::equal(l1, s2)))
                continue;

            if (l2BelongsToPolygon && (pip::equal(l2, s1) || pip::equal(l2, s2)))
                continue;

            if (pip::lineIntersectLine(l1, l2, s1, s2, normal))
                return true;

            if (pip::pointOnLine(l1, s1, s2))
                return true;

            if (pip::pointOnLine(l2, s1, s2))
                return true;
        }

        return false;
    }

    // The area-weighted centroid of a planar polygon, from a triangle fan.
    template <typename P = Point>
    P centroidPolygon(const std::vector<P>& polygon, const P& normal)
    {
        const auto n = polygon.size();

        if (polygon.empty())
            return {};

        if (n < 3)
        {
            if (n == 1)
                return polygon.front();

            const auto middle = (Vector(polygon.front()) + Vector(polygon.back())) * 0.5;

            return pip::convert<P>(middle);
        }

        // Accumulate offsets to preserve small details far from the origin.
        const Vector origin(polygon[0]);
        const auto direction = pip::normalize(Vector(normal));

        auto u = Vector(polygon[1]) - origin;

        auto twiceArea = 0.0;
        Vector weightedSum{};

        for (size_t i = 2; i < n; ++i)
        {
            const auto v = Vector(polygon[i]) - origin;
            const auto weight = pip::dot(pip::cross(u, v), direction);

            weightedSum += (u + v) * weight;
            twiceArea += weight;

            u = v;
        }

        // Without area there is no centroid. With a unit normal the doubled area is a length squared,
        // so it is compared with epsilon squared.
        if (std::abs(twiceArea) <= epsilon2)
            return {};

        const auto invArea = 1.0 / (3.0 * twiceArea);

        const Vector centroid{origin.x + weightedSum.x * invArea, origin.y + weightedSum.y * invArea,
                              origin.z + weightedSum.z * invArea};

        return pip::convert<P>(centroid);
    }

    // The nearest vertex that p can see: no edge of the polygon lies between them.
    // Returns invalidIndex when there is none.
    template <typename P = Point>
    size_t getClosestVertex(const std::vector<P>& polygon, const P& p, const P& normal)
    {
        const auto n = polygon.size();

        if (n < 2)
            return invalidIndex;

        auto nearestDistance2 = (std::numeric_limits<double>::max)();
        auto nearestVertex = invalidIndex;

        for (size_t i = 0; i < n; ++i)
        {
            const P& q = polygon[i];

            const auto d2 = pip::distance2(p, q);

            if (d2 < nearestDistance2)
            {
                if (pip::lineIntersectPolygon(polygon, q, p, normal, true, false, false))
                    continue;

                nearestDistance2 = d2;
                nearestVertex = i;
            }
        }

        return nearestVertex;
    }

    // The nearest pair of vertices, one from each polygon, with no edge of either polygon between them.
    // Returns invalidIndex twice when there is none.
    template <typename P = Point>
    std::pair<size_t, size_t> getClosestVertex(const std::vector<P>& polygonA, const std::vector<P>& polygonB,
                                               const P& normal)
    {
        if (polygonA.empty() || polygonB.empty())
            return {invalidIndex, invalidIndex};

        auto nearestDistance2 = (std::numeric_limits<double>::max)();
        auto nearestVertex = std::pair(invalidIndex, invalidIndex);

        for (size_t i = 0; i < polygonA.size(); ++i)
        {
            const auto& q = polygonA[i];

            const auto j = pip::getClosestVertex(polygonB, q, normal);

            if (j == invalidIndex)
                continue;

            const auto& p = polygonB[j];

            const auto d2 = pip::distance2(p, q);

            if (d2 < nearestDistance2)
            {
                if (pip::lineIntersectPolygon(polygonA, q, p, normal, true, false, false))
                    continue;

                nearestDistance2 = d2;

                nearestVertex.first = i;
                nearestVertex.second = j;
            }
        }

        return nearestVertex;
    }

    //-------------------------------------------------------------------------------------------------------

    // Where a point lies along a direction: in front of a point, behind it, or level with it.
    enum class Position
    {
        Infront,
        Behind,
        OnLine
    };

    // Tells whether q lies in front of p, behind p or level with p, measured along the direction u.
    template <typename T = Point>
    Position position(const T& p, const T& u, const T& n, const T& q)
    {
        const auto& north = u;
        const auto  west = cross(n, north);

        const auto turn = pip::turn(p, west, n, q);

        if (turn == TurnDirection::Right)
            return Position::Infront;

        return turn == TurnDirection::Left ? Position::Behind : Position::OnLine;
    }

    // Finds where the line from p1 along v1 meets the line from p2 along v2. mu1 and mu2 are the
    // distances along v1 and v2, in units of their length. False if there is no unique crossing.
    template <typename T = Point>
    bool lineIntersect(const T& p1, const T& v1, const T& p2, const T& v2, double& mu1, double& mu2)
    {
        const auto offset = Vector(p2) - Vector(p1);

        // Lines that start at the same point meet there, at distance 0 on both. Any other crossing keeps its sign.
        if (pip::zero(offset, 0.0))
        {
            mu1 = mu2 = 0.0;
            return true;
        }

        if (pip::zero(v1, 0.0) || pip::zero(v2, 0.0))
            return false;

        // Even a very small angle between the lines counts as a crossing.
        return pip::closestPointParameters(offset, Vector(v1), Vector(v2), mu1, mu2);
    }

    // True when the point lies inside the polygon. Both must lie in the same plane.
    // A ray from the point is followed in one direction, and every crossing of the polygon is counted.
    // An odd count means inside. The point is only inside if edges cross the line both in front
    // of it and behind it.
    template <typename T = Point>
    bool pointInPolygon(const std::vector<T>& polygon, const T& point)
    {
        const auto n = pip::sizePolygon(polygon);

        if (n < 3)
            return false;

        const auto normal = pip::normalPolygon(polygon);
        const auto orientation = pip::orthogonal(normal);

        std::vector<size_t> intersectedSegments;
        bool negHit = false;
        bool posHit = false;

        auto side = pip::turn(point, orientation, normal, polygon.front(), 0.0);

        for (size_t i = 0; i < n; ++i)
        {
            const auto& p1 = polygon[i];
            const auto& p2 = polygon[pip::nextIndex(n, i)];

            const auto previous = side;
            side = pip::turn(point, orientation, normal, p2, 0.0);

            // A point on an edge that lies along the ray is not inside. It is on the edge when it lies
            // between the two ends.
            if (previous == TurnDirection::NoTurn && side == TurnDirection::NoTurn)
            {
                const auto a = Vector(p1) - Vector(point);
                const auto b = Vector(p2) - Vector(point);

                if (pip::dot(a, b) <= 0.0)
                    return false;
            }

            // A vertex on the ray counts as not right, for both edges that share it.
            // Only an edge that changes between right and not right crosses the ray.
            const bool wasRight = previous == TurnDirection::Right;
            const bool isRight = side == TurnDirection::Right;

            if (wasRight == isRight)
                continue;

            const auto u = Vector(p2) - Vector(p1);

            double mus, mur;

            if (!pip::lineIntersect(Vector(p1), u, Vector(point), Vector(orientation), mus, mur))
                continue;

            if (mur < 0.0)
            {
                negHit = true;
                continue;
            }

            if (mur > 0.0)
                posHit = true;

            intersectedSegments.push_back(i);
            intersectedSegments.push_back(i + 1);
        }

        if (negHit && !posHit)
            return false; // Every crossing is behind the point, so it is outside.

        if (posHit && !negHit)
            return false; // Every crossing is in front of the point, so it is outside.

        auto& is = intersectedSegments;

        if (is.size() < 2)
            return false;

        std::transform(is.begin(), is.end(), is.begin(), [n](size_t i) { return i % n; });

        auto       item = is.begin();
        const auto tail = is.end();

        // Crossings at a shared vertex on the ray form a group. A group is counted once for each change
        // between right and not right, so a touch adds twice or not at all.
        std::vector<std::vector<size_t>> sequenceIntersectedSegments;

        while (item != tail)
        {
            auto next = item + 1;

            if (next + 1 != tail)
            {
                while (*next == *(next + 1))
                {
                    next = next + 2;

                    if (next + 1 == tail)
                        break;
                }
            }

            sequenceIntersectedSegments.emplace_back(item, next + 1);

            item = next + 1;
        }

        size_t count(0);

        for (auto& sequence : sequenceIntersectedSegments)
        {
            if (sequence.size() < 2)
                continue;

            if (sequence.size() > 2)
                sequence.erase(std::unique(sequence.begin(), sequence.end()), sequence.end());

            const auto& first = polygon[sequence.front()];
            auto right = pip::turn(point, orientation, normal, first, 0.0) == TurnDirection::Right;

            for (size_t i = 1; i < sequence.size(); ++i)
            {
                const auto& q = polygon[sequence[i]];
                const auto nextRight = pip::turn(point, orientation, normal, q, 0.0) == TurnDirection::Right;

                if (right != nextRight)
                    ++count;

                right = nextRight;
            }
        }

        return (count % 2 == 0) ? false : true;
    }
}
#endif // POINT_IN_POLYGON
