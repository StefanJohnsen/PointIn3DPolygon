#pragma once

/*
  PointInPolygon.h

  C++17 header for testing whether a point lies inside a planar 3D polygon.

  Copyright (c) 2024 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com

  This software is released under the MIT License.

  The turn and area calculations use expansion arithmetic adapted from Jonathan Richard
  Shewchuk's public-domain predicates.c (1996). See https://www.cs.cmu.edu/~quake/robust.html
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

	static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

	using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

    struct Point
    {
        Point() = default;

        Point(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
    };

    inline bool equal(double a, double b, double eps)
    {
        return std::fabs(a - b) <= eps;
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

    inline double magnitude(double x, double y, double z)
    {
        const double squared = pip::magnitude2(x, y, z);

        if (std::isnormal(squared))
            return std::sqrt(squared);

        return std::hypot(x, y, z);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q, double eps)
    {
        if (!pip::equal(p.x, q.x, eps))
            return false;

        if (!pip::equal(p.y, q.y, eps))
            return false;

        return pip::equal(p.z, q.z, eps);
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

    template <typename T>
    T add(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) + q.x;
        const double y = static_cast<double>(p.y) + q.y;
        const double z = static_cast<double>(p.z) + q.z;

        return {static_cast<decltype(p.x)>(x), static_cast<decltype(p.y)>(y), static_cast<decltype(p.z)>(z)};
    }

    template <typename T>
    T subtract(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return {static_cast<decltype(p.x)>(x), static_cast<decltype(p.y)>(y), static_cast<decltype(p.z)>(z)};
    }

    template <typename T>
    T multiply(const T& v, double factor)
    {
        return {static_cast<decltype(v.x)>(v.x * factor), static_cast<decltype(v.y)>(v.y * factor),
                static_cast<decltype(v.z)>(v.z * factor)};
    }

    template <typename T>
    T divide(const T& v, double factor)
    {
        if (factor == 0.0)
            throw std::runtime_error("Division by zero is not allowed.");

        return {static_cast<decltype(v.x)>(v.x / factor), static_cast<decltype(v.y)>(v.y / factor),
                static_cast<decltype(v.z)>(v.z / factor)};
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
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return pip::magnitude2(x, y, z);
    }

    template <typename T = Point>
    double distance(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return pip::magnitude(x, y, z);
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        double x = p.x;
        double y = p.y;
        double z = p.z;

        double squared = pip::magnitude2(x, y, z);

        // The direction can be represented even when the length overflows or rounds to a subnormal.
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

        return {
            static_cast<decltype(p.x)>(x * invLength),
            static_cast<decltype(p.y)>(y * invLength),
            static_cast<decltype(p.z)>(z * invLength)
        };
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
		const double ux = u.x;
		const double uy = u.y;
		const double uz = u.z;

		const double vx = v.x;
		const double vy = v.y;
		const double vz = v.z;

        const auto x = static_cast<decltype(u.x)>(uy * vz - uz * vy);
        const auto y = static_cast<decltype(u.y)>(uz * vx - ux * vz);
        const auto z = static_cast<decltype(u.z)>(ux * vy - uy * vx);

		return {x, y, z};
	}

	enum class TurnDirection : int8_t
	{
		Right = 1,
		Left = -1,
		NoTurn = 0
	};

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

        Expansion(double a, double b, int exponent)
        {
            if (a == b)
                return;

            add(std::scalbn(a, exponent));
            add(-std::scalbn(b, exponent));
        }

        // Scale by powers of two to keep products and squares in range.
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

        double leading() const
        {
            return terms.empty() ? 0.0 : terms.back();
        }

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

    // Evaluate ((q - p) x (b - a)) . n from the original coordinates. Keep the low parts
    // of both subtractions and compare the squared distance without rounding a square root.
    template <typename T>
    TurnDirection exactTurn(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        // The distance tolerance scales with q - p.
        const int u = Expansion::shift(a, b);
        const int v = Expansion::shift(p, q, tolerance);

        const Expansion ux(b.x, a.x, u), uy(b.y, a.y, u), uz(b.z, a.z, u);

        const Expansion vx(q.x, p.x, v), vy(q.y, p.y, v), vz(q.z, p.z, v);

        const auto side = (vy * uz - vz * uy) * Expansion(n.x) +
                          (vz * ux - vx * uz) * Expansion(n.y) +
                          (vx * uy - vy * ux) * Expansion(n.z);

        if (side.leading() == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.0)
        {
            const Expansion distance(std::scalbn(tolerance, v));
            const auto length2 = ux * ux + uy * uy + uz * uz;

            if ((side * side - distance * distance * length2).leading() <= 0.0)
                return TurnDirection::NoTurn;
        }

        return side.leading() > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

    template <typename T>
    TurnDirection turnVectors(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        const double ux = static_cast<double>(b.x) - a.x;
        const double uy = static_cast<double>(b.y) - a.y;
        const double uz = static_cast<double>(b.z) - a.z;

        const double vx = static_cast<double>(q.x) - p.x;
        const double vy = static_cast<double>(q.y) - p.y;
        const double vz = static_cast<double>(q.z) - p.z;

        if ((ux == 0.0 && uy == 0.0 && uz == 0.0) || (vx == 0.0 && vy == 0.0 && vz == 0.0))
            return TurnDirection::NoTurn;

        const double yz = vy * uz, zy = vz * uy;
        const double zx = vz * ux, xz = vx * uz;
        const double xy = vx * uy, yx = vy * ux;

        const double side = (yz - zy) * n.x + (zx - xz) * n.y + (xy - yx) * n.z;

        const double length2 = pip::magnitude2(ux, uy, uz);

        if (tolerance > 0.0 && length2 < (std::numeric_limits<double>::min)())
            return pip::exactTurn(a, b, p, q, n, tolerance);

        const double limit = tolerance > 0.0 ? tolerance * std::sqrt(length2) : 0.0;

        // Bound roundoff before cancellation. The longest term uses two subtractions, two products
        // and three sums. Leave room for the rounded bound and the distance comparison as well.
        const double sum = (std::abs(yz) + std::abs(zy)) * std::abs(n.x) +
                           (std::abs(zx) + std::abs(xz)) * std::abs(n.y) +
                           (std::abs(xy) + std::abs(yx)) * std::abs(n.z);

        constexpr double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
        const double error = roundoff * (sum + limit) + (std::numeric_limits<double>::min)();

        if (std::abs(side) > limit + error)
            return side > 0.0 ? TurnDirection::Right : TurnDirection::Left;

        if (std::abs(side) < limit - error)
            return TurnDirection::NoTurn;

        return pip::exactTurn(a, b, p, q, n, tolerance);
    }

    // Use a unit normal for distance tolerances. Zero tolerance tests the sign alone.
    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, double tolerance = epsilon)
    {
        return pip::turnVectors(T{0.0, 0.0, 0.0}, u, p, q, n, tolerance);
    }

    // Keep both endpoints so the fallback can recover rounding in b - a.
    template <typename T = Point>
    TurnDirection turnOnLine(const T& a, const T& b, const T& n, const T& q, double tolerance = epsilon)
    {
        return pip::turnVectors(a, b, a, q, n, tolerance);
    }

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

        const T& p0 = polygon[0];

        for (size_t i = 1; i < n; ++i)
        {
            const T& p1 = polygon[i];
            const auto u = pip::subtract(p1, p0);

            if (pip::magnitude2(u) <= epsilon2)
                continue;

            for (size_t j = i + 1; j < n; ++j)
            {
                const auto v = pip::subtract(polygon[j], p1);

                if (pip::magnitude2(v) <= epsilon2)
                    continue;

                const auto normal = pip::cross(v, u);

                if (pip::dot(normal, normal) > epsilon2 * epsilon2)
                {
                    // A triangle in a concave polygon can have the opposite winding.
                    const auto direction = pip::normalize(normal);
                    return pip::dot(direction, area) < 0.0 ? pip::multiply(direction, -1.0) : direction;
                }
            }
        }

        return {0.0, 0.0, 1.0};
    }

    // Recover both coordinate differences from the original endpoints before multiplying.
    inline Point preciseTriangleArea(const Point& a, const Point& b, const Point& c)
    {
        // Keep small components when the edges span very different scales. Each difference can
        // double its largest coordinate, and the cross product subtracts two such products.
        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int u = target + Expansion::shift(a, b);
        const int v = target + Expansion::shift(a, c);

        const Expansion ux(b.x, a.x, u), uy(b.y, a.y, u), uz(b.z, a.z, u);

        const Expansion vx(c.x, a.x, v), vy(c.y, a.y, v), vz(c.z, a.z, v);

        const auto x = (uy * vz - uz * vy).value();
        const auto y = (uz * vx - ux * vz).value();
        const auto z = (ux * vy - uy * vx).value();

        return {std::scalbn(x, -u - v), std::scalbn(y, -u - v), std::scalbn(z, -u - v)};
    }

    template <typename T = Point>
    T triangleAreaVector(const T& p0, const T& p1, const T& p2)
    {
        const Point a{static_cast<double>(p0.x), static_cast<double>(p0.y), static_cast<double>(p0.z)};
        const Point b{static_cast<double>(p1.x), static_cast<double>(p1.y), static_cast<double>(p1.z)};
        const Point c{static_cast<double>(p2.x), static_cast<double>(p2.y), static_cast<double>(p2.z)};

        const auto u = pip::subtract(b, a);
        const auto v = pip::subtract(c, a);

        auto area = pip::cross(u, v);

        // Nearly parallel edges amplify roundoff. This bound only selects the more precise calculation.
        constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
        const double area2 = pip::magnitude2(area);
        const double limit = margin * (pip::magnitude2(u) * pip::magnitude2(v));
        const bool reliable = area2 > limit && std::isfinite(area2) && limit >= (std::numeric_limits<double>::min)();

        if (!reliable)
            area = pip::preciseTriangleArea(a, b, c);

        return {static_cast<decltype(p0.x)>(area.x), static_cast<decltype(p0.y)>(area.y),
                static_cast<decltype(p0.z)>(area.z)};
    }

    // Recompute one projection from the original coordinates. Keep all signed products
    // in one expansion so that cancellation between edges preserves the low terms.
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

    // Sum Newell's terms relative to the first vertex to preserve small faces far from the origin.
    template <typename T = Point>
    T polygonAreaVector(const std::vector<T>& polygon)
    {
        const auto n = pip::sizePolygon(polygon);

        if (n < 3)
            return {0.0, 0.0, 0.0};

        // Polygon normals follow the clockwise winding convention.
        if (n == 3)
            return pip::multiply(pip::triangleAreaVector(polygon[0], polygon[1], polygon[2]), -1.0);

        const auto& origin = polygon.front();
        Point item{}, extent{};

        double ax = 0.0, ay = 0.0, az = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            const auto& p = polygon[pip::nextIndex(n, i)];

            const Point next{static_cast<double>(p.x) - static_cast<double>(origin.x),
                             static_cast<double>(p.y) - static_cast<double>(origin.y),
                             static_cast<double>(p.z) - static_cast<double>(origin.z)};

            extent.x = (std::max)(extent.x, std::abs(next.x));
            extent.y = (std::max)(extent.y, std::abs(next.y));
            extent.z = (std::max)(extent.z, std::abs(next.z));

            ax += (next.y - item.y) * (next.z + item.z);
            ay += (next.z - item.z) * (next.x + item.x);
            az += (next.x - item.x) * (next.y + item.y);

            item = next;
        }

        // Each Newell term is bounded by four times the product of the two extents.
        // Allow for rounding the offsets, forming the term and summing n terms.
        const double count = static_cast<double>(n);
        const double factor = 4.0 * count * (count + 8.0) * std::numeric_limits<double>::epsilon();

        const auto uncertain = [factor](double area, double x, double y)
        {
            if (x == 0.0 || y == 0.0)
                return area != 0.0;

            const double error = factor * (x * y);
            return !std::isnormal(area) || std::abs(area) <= error;
        };

        if (uncertain(ax, extent.y, extent.z))
            ax = pip::precisePolygonArea(polygon, n, &T::y, &T::z);

        if (uncertain(ay, extent.z, extent.x))
            ay = pip::precisePolygonArea(polygon, n, &T::z, &T::x);

        if (uncertain(az, extent.x, extent.y))
            az = pip::precisePolygonArea(polygon, n, &T::x, &T::y);

        return {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                static_cast<decltype(T::z)>(az)};
    }

    template <typename T = Point>
    T normalPolygon(const std::vector<T>& polygon)
    {
        const auto area = pip::polygonAreaVector(polygon);

        if (pip::dot(area, area) <= epsilon2 * epsilon2)
        {
            // Repeating the cross product in double can give a collinear triangle a spurious normal.
            if (pip::zero(area, 0.0) && pip::sizePolygon(polygon) == 3)
                return {0.0, 0.0, 1.0};

            return pip::fastApproxNormalPolygon(polygon, area);
        }

        return pip::normalize(area);
    }

    // A vector at right angles to the normal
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

    // Tests whether point q lies inside the sector at p that is swept from vector u to vector v
    template <typename T = Point>
    bool pointInSector(const T& p, const T& u, const T& v, const T& q, const T& normal)
    {
        const auto insideU = pip::turn(p, u, normal, q) != TurnDirection::Right;
        const auto insideV = pip::turn(p, v, normal, q) != TurnDirection::Left;

        if (insideU == insideV)
            return insideU;

        // Only a reflex sector includes a point that passes just one boundary test.
        // Use the sign alone to distinguish a narrow sector from its complement.
        return pip::turn(T{0.0, 0.0, 0.0}, u, normal, v, 0.0) == TurnDirection::Right;
    }

    // Convert before subtraction to preserve small offsets along long edges.
    struct Vector
    {
        Vector() : x(0.0), y(0.0), z(0.0)
        {
        }

        Vector(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        template <typename T>
        explicit Vector(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        Vector operator-(const Vector& other) const
        {
            return pip::subtract(*this, other);
        }

        double x, y, z;
    };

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
        const int u = Expansion::shift(a, b);
        const int v = Expansion::shift(c, d);
        const int w = Expansion::shift(a, c, epsilon);

        const Expansion ux(b.x, a.x, u), uy(b.y, a.y, u), uz(b.z, a.z, u);

        const Expansion vx(d.x, c.x, v), vy(d.y, c.y, v), vz(d.z, c.z, v);

        const Expansion wx(c.x, a.x, w), wy(c.y, a.y, w), wz(c.z, a.z, w);

        const auto x = uy * vz - uz * vy;
        const auto y = uz * vx - ux * vz;
        const auto z = ux * vy - uy * vx;

        const auto gap = wx * x + wy * y + wz * z;

        if (gap.leading() == 0.0)
            return true;

        const Expansion nx(normal.x), ny(normal.y), nz(normal.z);
        const auto projection = nx * x + ny * y + nz * z;
        const auto length2 = nx * nx + ny * ny + nz * nz;

        const Expansion distance(std::scalbn(epsilon, w));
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

        // On the same side, measure the distance past the nearer endpoint along the segment.
        const auto first = std::abs(pip::dot(pip::triangleAreaVector(a, b, c), normal));
        const auto last = std::abs(pip::dot(pip::triangleAreaVector(a, b, d), normal));

        if (first == last)
            return false;

        const auto ratio = (std::min)(first, last) / (std::max)(first, last);
        return ratio <= epsilon / (pip::magnitude(d - c) + epsilon);
    }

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

        const auto onSegment = [](const double t, const Vector& v)
        {
            if (t >= 0.0 && t <= 1.0)
                return true;

            // Convert the excess fraction to a distance along the segment.
            const auto excess = t < 0.0 ? t : t - 1.0;
            return excess * excess * pip::dot(v, v) <= epsilon2;
        };

        const auto offset = c - a;
        double t1 = 0.0, t2 = 0.0;
        Vector plane;

        if (pip::closestPointParameters(offset, v1, v2, t1, t2, &plane) &&
            onSegment(t1, v1) && onSegment(t2, v2))
        {
            const auto dx = v1.x * t1 - v2.x * t2 - offset.x;
            const auto dy = v1.y * t1 - v2.y * t2 - offset.y;
            const auto dz = v1.z * t1 - v2.z * t2 - offset.z;

            if (pip::magnitude2(dx, dy, dz) <= epsilon2)
                return pip::crossesLine(a, b, c, d, plane) && pip::crossesLine(c, d, a, b, plane);
        }

        // Nearly parallel segments can cross even when the line parameters are unreliable.
        // Compare signs without a distance tolerance so a shallow crossing survives.
        const auto straddles = [&normal](const T& p, const T& q, const T& r, const T& s)
        {
            return pip::turnOnLine(p, q, normal, r, 0.0) != pip::turnOnLine(p, q, normal, s, 0.0);
        };

        if (!straddles(l1, l2, s1, s2) || !straddles(s1, s2, l1, l2))
            return false;

        return pip::crossingWithinTolerance(a, b, c, d, Vector(normal));
    }

    // Test the distance from p to the finite segment [l1, l2].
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

        // Test from each endpoint to avoid rounding an interior projection up to the full length.
        if (pip::dot(v, u) <= 0.0)
            return pip::dot(v, v) <= epsilon2;

        const auto w = point - b;

        if (pip::dot(w, u) >= 0.0)
            return pip::dot(w, w) <= epsilon2;

        const auto area = pip::triangleAreaVector(a, b, point);
        return pip::magnitude(area) <= epsilon * pip::magnitude(u);
    }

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

    // The area-weighted centroid of a planar polygon, from a triangle fan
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

            return pip::multiply(pip::add(polygon.front(), polygon.back()), 0.5);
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

            weightedSum.x += (u.x + v.x) * weight;
            weightedSum.y += (u.y + v.y) * weight;
            weightedSum.z += (u.z + v.z) * weight;
            twiceArea += weight;

            u = v;
        }

        // The unit normal keeps the doubled area in squared model units.
        if (std::abs(twiceArea) <= epsilon2)
            return {};

        const auto invArea = 1.0 / (3.0 * twiceArea);

        return {
            static_cast<decltype(normal.x)>(origin.x + weightedSum.x * invArea),
            static_cast<decltype(normal.y)>(origin.y + weightedSum.y * invArea),
            static_cast<decltype(normal.z)>(origin.z + weightedSum.z * invArea)
        };
    }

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

	enum class Position
	{
		Infront,
		Behind,
		OnLine
	};

	template <typename T = Point>
	Position position(const T& p, const T& u, const T& n, const T& q)
	{
		const auto& north = u;
		const auto  west = cross(n, north);

		const auto turn = pip::turn(p, west, n, q);

		return turn == TurnDirection::Right ? Position::Infront : turn == TurnDirection::Left ? Position::Behind : Position::OnLine;
	}

    template <typename T = Point>
    bool lineIntersect(const T& p1, const T& v1, const T& p2, const T& v2, double& mu1, double& mu2)
    {
        const auto offset = Vector(p2) - Vector(p1);

        // Only a shared origin has two zero parameters. Preserve the sign of every other crossing.
        if (pip::zero(offset, 0.0))
        {
            mu1 = mu2 = 0.0;
            return true;
        }

        if (pip::zero(v1, 0.0) || pip::zero(v2, 0.0))
            return false;

        // A ray crossing still counts at arbitrarily small angles.
        return pip::closestPointParameters(offset, Vector(v1), Vector(v2), mu1, mu2);
    }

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

            // A ray along an edge must not count a point on that edge as inside.

            if (previous == TurnDirection::NoTurn && side == TurnDirection::NoTurn)
            {
                const auto a = pip::subtract(p1, point);
                const auto b = pip::subtract(p2, point);

                if (pip::dot(a, b) <= 0.0)
                    return false;
            }

            // Both edges sharing a vertex on the ray must assign it to the same side.
            const bool wasRight = previous == TurnDirection::Right;
            const bool isRight = side == TurnDirection::Right;

            if (wasRight == isRight)
                continue;

            const auto u = pip::subtract(p2, p1);

            double mus, mur;

            if (!pip::lineIntersect(p1, u, point, orientation, mus, mur))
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
            return false; //All hit behind  - > Outside

        if (posHit && !negHit)
            return false; //All hit in front - > Outside

		auto& is = intersectedSegments;

        if (is.size() < 2)
            return false;

		std::transform(is.begin(), is.end(), is.begin(), [n](size_t i) { return i % n; });

		auto       item = is.begin();
		const auto tail = is.end();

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
