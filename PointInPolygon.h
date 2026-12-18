#pragma once

/*
  PointInPolygon.h

  C++ Template Class for testing if a point is inside a polygon

  Copyright (c) 2024 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com

  This software is released under the MIT License.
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

#ifndef PIP_EPSILON
#define PIP_EPSILON 1e-6f
#endif

namespace pip
{
    static constexpr float epsilon = PIP_EPSILON;
	static constexpr float epsilon2 = epsilon * epsilon;

	static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

	using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

	struct Point
	{
		Point() : x(0.0f), y(0.0f), z(0.0f) {}
		Point(const float& x, const float& y, const float& z) : x(x), y(y), z(z) {}
		float x;
		float y;
		float z;
	};

	inline bool equal(const double& a, const double& b, const float& eps)
	{
		return std::fabs(a - b) <= eps;
	}

	inline bool equal(const float& a, const float& b, const float& eps)
	{
		return std::fabs(a - b) <= eps;
	}

	inline bool equal(const double& a, const double& b)
	{
		return pip::equal(a, b, epsilon);
	}

	inline bool equal(const float& a, const float& b)
	{
		return pip::equal(a, b, epsilon);
	}

	inline bool zero(const double& f)
	{
		return pip::equal(f, 0);
	}

	inline bool zero(const float& f)
	{
		return pip::equal(f, 0.f);
	}

	inline bool unit(const double& f)
	{
		return pip::equal(f, 1);
	}

	inline bool unit(const float& f)
	{
		return pip::equal(f, 1.f);
	}

	inline double magnitude(const double& x, const double& y, const double& z)
	{
		return std::sqrt(x * x + y * y + z * z);
	}

	inline float magnitude(const float& x, const float& y, const float& z)
	{
		return std::sqrt(x * x + y * y + z * z);
	}

	inline double magnitude2(const double& x, const double& y, const double& z)
	{
		return x * x + y * y + z * z;
	}

	inline float magnitude2(const float& x, const float& y, const float& z)
	{
		return x * x + y * y + z * z;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q, const float& eps)
	{
		if (!pip::equal(p.x, q.x, eps)) return false;
		if (!pip::equal(p.y, q.y, eps)) return false;
		if (!pip::equal(p.z, q.z, eps)) return false;

		return true;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q)
	{
		if (!pip::equal(p.x, q.x)) return false;
		if (!pip::equal(p.y, q.y)) return false;
		if (!pip::equal(p.z, q.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p)
	{
		if (!pip::zero(p.x)) return false;
		if (!pip::zero(p.y)) return false;
		if (!pip::zero(p.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p, const float& tolerance)
	{
		if (!pip::equal(p.x, {}, tolerance)) return false;
		if (!pip::equal(p.y, {}, tolerance)) return false;
		if (!pip::equal(p.z, {}, tolerance)) return false;

		return true;
	}

	template <typename T>
	T add(const T& p, const T& q)
	{
		return { p.x + q.x, p.y + q.y, p.z + q.z };
	}

	template <typename T>
	T subtract(const T& p, const T& q)
	{
		return { p.x - q.x, p.y - q.y, p.z - q.z };
	}

	template <typename T>
	T multiply(const T& v, float factor)
	{
		return { v.x * factor, v.y * factor, v.z * factor };
	}

	template <typename T>
	T divide(const T& v, float factor)
	{
        if (factor == 0.f)
			throw std::runtime_error("Division by zero is not allowed.");

		return { v.x / factor, v.y / factor, v.z / factor };
	}

    template <typename T = Point>
    auto magnitude(const T& u)
    {
        return pip::magnitude(u.x, u.y, u.z);
    }

    template <typename T = Point>
    auto magnitude2(const T& u)
    {
        return pip::magnitude2(u.x, u.y, u.z);
    }

    template <typename T = Point>
    auto distance(const T& p, const T& q)
    {
        return pip::magnitude(pip::subtract(p, q));
    }

    template <typename T = Point>
    auto distance2(const T& p, const T& q)
    {
        return pip::magnitude2(pip::subtract(p, q));
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        const double x = p.x;
        const double y = p.y;
        const double z = p.z;

        const auto length = pip::magnitude(x, y, z);

        if (length == 0.0)
            return p;

        const auto invLength = 1.0 / length;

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

    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, float tolerance = epsilon)
    {
        const auto v = pip::subtract(q, p);
        const auto side = pip::dot(pip::cross(v, u), n);

        if (side == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.f)
        {
            const auto limit2 = tolerance * tolerance * pip::dot(u, u);
            if (side * side <= limit2)
                return TurnDirection::NoTurn;
        }

        return side > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

	template <typename T = Point>
	size_t sizePolygon(const std::vector<T>& polygon)
	{
		const auto n = polygon.size();

		if (n < 2) return 0;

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
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {0.f, 0.f, 0.f})
    {
        const auto n = polygon.size();

        if (n < 3)
            return {0.0f, 0.0f, 1.0f};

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
                    return pip::dot(direction, area) < 0.0 ? pip::multiply(direction, -1.f) : direction;
                }
            }
        }

        return {0.0f, 0.0f, 1.0f};
    }

	// The cross product is taken from the corner opposite the shortest side,
	// which keeps the precision on a skinny triangle
	template <typename T = Point>
	T triangleAreaVector(const T& p0, const T& p1, const T& p2)
	{
		const auto u0 = pip::subtract(p0, p2);
		const auto u1 = pip::subtract(p1, p0);
		const auto u2 = pip::subtract(p2, p1);

		const auto s01 = pip::magnitude2(u1);
		const auto s12 = pip::magnitude2(u2);
		const auto s20 = pip::magnitude2(u0);

		if (s01 <= s12 && s01 <= s20)
			return pip::cross(u2, u0);
		if (s12 <= s01 && s12 <= s20)
			return pip::cross(u0, u1);

		return pip::cross(u1, u2);
	}

	// Newell's method, summed in double so that coordinates far from the origin keep their precision
	template <typename T = Point>
	T polygonAreaVector(const std::vector<T>& polygon)
	{
		const auto n = pip::sizePolygon(polygon);

        if (n < 3)
            return {0.f, 0.f, 0.f};

		double ax(0.0), ay(0.0), az(0.0);

		for (size_t i = 0; i < n; i++)
		{
			const auto& item = polygon[i];
			const auto& next = polygon[pip::nextIndex(n, i)];

			ax += (static_cast<double>(next.y) - item.y) * (static_cast<double>(next.z) + item.z);
			ay += (static_cast<double>(next.z) - item.z) * (static_cast<double>(next.x) + item.x);
			az += (static_cast<double>(next.x) - item.x) * (static_cast<double>(next.y) + item.y);
		}

        const T area = {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                        static_cast<decltype(T::z)>(az)};

		if (n == 3)
		{
			const auto temp = pip::triangleAreaVector(polygon[0], polygon[1], polygon[2]);

			return pip::dot(temp, area) < 0.0 ? pip::multiply(temp, -1.f) : temp;
		}

		return area;
	}

	template <typename T = Point>
	T normalPolygon(const std::vector<T>& polygon)
	{
		const auto area = pip::polygonAreaVector(polygon);

        if (pip::dot(area, area) <= epsilon2 * epsilon2)
            return pip::fastApproxNormalPolygon(polygon, area);

		return pip::normalize(area);
	}

    // A vector at right angles to the normal
    template <typename T = Point>
    T orthogonal(const T& normal)
    {
        const T x = {1.f, 0.f, 0.f};
        const T y = {0.f, 1.f, 0.f};

        if (normal.x == 0.f && normal.y == 0.f)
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

	//https://paulbourke.net/geometry/pointlineplane/lineline.c
	template <typename T = Point>
	bool lineIntersect(const T& P1, const T& V1, const T& P2, const T& V2, double& mu1, double& mu2)
	{
		const T v13 = { P1.x - P2.x , P1.y - P2.y , P1.z - P2.z };

        if (zero(v13))
        {
            mu1 = mu2 = 0.0;
            return true;
        }

		const auto& v21 = V1;

		if (zero(v21)) return false;

		const auto& v43 = V2;

		if (zero(v43)) return false;

		const auto d1343 = dot(v13, v43);
		const auto d4321 = dot(v43, v21);
		const auto d1321 = dot(v13, v21);
		const auto d4343 = dot(v43, v43);
		const auto d2121 = dot(v21, v21);

		const auto denom = d2121 * d4343 - d4321 * d4321;

		if (denom == 0.0f) return false; //Diverge from Paul Bourke

		const auto numer = d1343 * d4321 - d1321 * d4343;

		mu1 = numer / denom;
		mu2 = (d1343 + d4321 * (mu1)) / d4343;

		return true;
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
        auto side = pip::turn(point, orientation, normal, polygon.front(), 0.f);

        for (size_t i = 0; i < n; ++i)
        {
            const auto& p1 = polygon[i];
            const auto& p2 = polygon[pip::nextIndex(n, i)];
            const auto previous = side;
            side = pip::turn(point, orientation, normal, p2, 0.f);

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

		if (negHit && !posHit) return false; //All hit behind  - > Outside
		if (posHit && !negHit) return false; //All hit in front - > Outside

		auto& is = intersectedSegments;

		if (is.size() < 2) return false;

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
            auto right = pip::turn(point, orientation, normal, first, 0.f) == TurnDirection::Right;

            for (size_t i = 1; i < sequence.size(); ++i)
            {
                const auto& q = polygon[sequence[i]];
                const auto nextRight = pip::turn(point, orientation, normal, q, 0.f) == TurnDirection::Right;

                if (right != nextRight)
                    ++count;

                right = nextRight;
            }
		}

		return (count % 2 == 0) ? false : true;
	}
}
#endif // POINT_IN_POLYGON
