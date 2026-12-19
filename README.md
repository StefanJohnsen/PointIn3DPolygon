# Point in 3D polygon
A header-only file providing a template-based solution for determining if a point resides within a three-dimensional non-complex polygon. It uses only the C++ standard library.

### Compatibility and Dependencies
- C++17 or later
- Standard Template Library (STL)

![PointInPolygon](https://github.com/StefanJohnsen/PointInPolygon/blob/main/pictures/pic-01.png)
*The stress test results for the PointInPolygon function applied to a 3D planar polygon with 180.000 test points. More test results can be found [here](Polygons-obj/README.md)*

### Supported polygons
The solution works for all kinds of 3D non-complex polygons, concave or convex, open or closed.

### OS Support
- Windows
- Linux
- macOS

### Usage
Copy `PointInPolygon.h` to your project and include the file.

```
#include <iostream>
#include "PointInPolygon.h"

using namespace pip;

int main()
{
	std::vector<Point> polygon;

	polygon.emplace_back(0.0f, 0.0f, 0.0f);
	polygon.emplace_back(2.0f, 0.0f, 0.0f);
	polygon.emplace_back(2.0f, 2.0f, 0.0f);
	polygon.emplace_back(0.0f, 2.0f, 0.0f);

	const Point p = {1.0f , 1.0f , 0.0f};

	if( pip::pointInPolygon(polygon, p) )
		std::cout << "Point inside polygon!\n";
	else
		std::cout << "Point outside polygon!\n";

	return 0;
}
```

## Geometry and tests

[Robust calculations for 3D polygons](math/README.md) explains how the code handles rounding, thin faces and nearly parallel lines. The [illustrated examples](math/Examples.md) and [offline viewer](math/Explore.html) introduce the geometry.

The [math tests](math/MathTests.cpp) and [point-in-polygon tests](test/PointInPolygonTests.cpp) are separate C++17 programs. Follow the [build instructions](math/README.md#run-the-math-tests) for the first suite. For the second, use `test/PointInPolygonTests.cpp` as the source file and `PointInPolygonTests` as the executable name.

## Orientation in 3D

Use `turn(p, u, normal, q)` for a line through `p` with direction `u`. When you have both endpoints, use `turnOnLine(a, b, normal, q)` to keep the original coordinates available if rounding affects `b - a`.

Both functions return `Left`, `Right` or `NoTurn`. With a unit normal and points in the same plane, the default tolerance is a perpendicular distance of `1e-6` in model units. Pass `0.0` as the last argument to test the sign alone.

The fast calculation uses `double` and estimates roundoff in both the determinant and the distance limit. When roundoff could change the answer, the test recomputes the 3D determinant and, if needed, the distance comparison using floating-point expansions. This C++17 adaptation uses `std::fma` to recover product errors. Use finite coordinates, round-to-nearest arithmetic and no fast-math optimizations. Extreme differences in scale can still cause underflow.

The expansion arithmetic is adapted from Jonathan Richard Shewchuk's public-domain [predicates.c](https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c). See his [original implementation notes](https://www.cs.cmu.edu/~quake/robust.html) and [Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf) (1997).

## License
This software is released under the MIT License terms.

