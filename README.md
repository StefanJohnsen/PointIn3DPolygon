[![Two points in the plane of a U-shaped polygon. The green point gives three crossings and the orange point gives two.](pictures/banner.png)](pictures/banner.svg)

# Point in 3D polygon

[PointInPolygon.h](PointInPolygon.h) is a single C++ header for testing whether a point lies inside a planar 3D polygon. The polygon can face any direction in space.

### Compatibility and Dependencies
- C++17 or later
- Standard Template Library (STL)

### Supported polygons
- Use one convex or concave contour with at least three distinct vertices and a nonzero area. Its edges must not cross.
- **The point and the polygon must lie in the same plane.** The routine assumes this when it counts crossings.
- List the vertices clockwise or counterclockwise. Repeating the first vertex at the end is optional.

### OS Support
- Windows
- Linux
- macOS

### Usage

Copy `PointInPolygon.h` to your project and include it. The eight vertices below form the U in the banner, in the plane `z = x`.

```cpp
#include <iostream>
#include <vector>

#include "PointInPolygon.h"

using pip::Point;

int main()
{
    const std::vector<Point> polygon{
        {0, 0, 0}, {8, 0, 8}, {8, 6, 8}, {6, 6, 6},
        {6, 2, 6}, {2, 2, 2}, {2, 6, 2}, {0, 6, 0}
    };

    const Point inside{1, 4, 1};
    const Point outside{4, 4, 4};
    const Point onLine{2, 4, 2};

    std::cout << std::boolalpha;
    std::cout << "Inside   " << pip::pointInPolygon(polygon, inside) << '\n';
    std::cout << "Outside  " << pip::pointInPolygon(polygon, outside) << '\n';
    std::cout << "On edge  " << pip::pointOnLine(onLine, polygon[5], polygon[6]) << '\n';
    return 0;
}
```

```text
Inside   true
Outside  false
On edge  true
```

The point `onLine` lies halfway between `polygon[5]` and `polygon[6]`. Use `pointOnLine()` to check that edge because `pointInPolygon()` can give different answers on the edge when the vertex order changes.

`pip::pointInPolygon(polygon, point)` leaves the input unchanged. It returns `false` if fewer than three vertices remain after ignoring a repeated closing point. The first and last points count as equal when each coordinate differs by at most `PIP_EPSILON`.

To use your own point type, replace `using pip::Point;` with a type that has public `x`, `y` and `z` coordinates and supports brace initialization. Use `double` to keep small details when coordinates are large.

```cpp
struct Point
{
    double x, y, z;
};
```

### How it works

Follow each yellow ray to the right. Count only the crossings ahead of the starting point. An **odd** count means inside. An **even** count, including zero, means outside.

![Two views of the U. From the green point the ray exits, enters and exits again. From the orange point it enters and exits.](pictures/crossings.svg)
*The U from the banner is shown face on. The first crossing on the left is the point `onLine` from the example.*

| Starting point | Crossings ahead at `y = 4` | Count | Result |
| --- | --- | ---: | --- |
| Green, in the left arm | `x = 2, 6, 8` | 3 | `true` |
| Orange, in the gap | `x = 6, 8` | 2 | `false` |

At the tip of each arrow you are outside. Trace the ray backwards. Each crossing takes you from outside to inside or back again. After three crossings you are inside. After two you are outside.

The red arrows in the banner show the normal used to choose a ray in the plane of the polygon. Both edges at a vertex use `turn()` with zero distance tolerance to decide which side of the ray the vertex lies on. A crossing counts once. A touch counts twice or zero times, leaving the result unchanged.

## Practical example (test points on a falcon)

The face in [falcon.obj](test/falcon.obj) lists 88 points. The last repeats the first, leaving **87 distinct vertices**. Look at the notch under the beak. Two points just 0.375 units apart are both inside, yet their midpoint is outside.

![The falcon outline, 180,000 queries and a close-up of three adjacent points under the beak. A and C are inside. B is outside.](pictures/falcon.png)
*The small centre marks show the exact positions of A, B and C. The blue line passes between A and B, then between B and C.*

This example uses [WavefrontOBJ](https://github.com/StefanJohnsen/WavefrontOBJ) to read the face. Add `WavefrontOBJ.h` to your include path and run the example from the repository root. The [standalone tests](test/README.md#run-the-tests) read the same face with the standard library.

```cpp
#include <iostream>
#include <vector>

#include "WavefrontOBJ.h"
#include "PointInPolygon.h"

using pip::Point;
using Polygon = std::vector<Point>;

int main()
{
    std::vector<Polygon> polygons;

    if (obj::loadPolygons("test/falcon.obj", polygons) != 1)
        return 1;

    const auto& falcon = polygons.front();
    const Point a{65.84375, 62.46875, 12.446};
    const Point b{66.03125, 62.46875, 12.446};
    const Point c{66.21875, 62.46875, 12.446};

    std::cout << std::boolalpha;
    std::cout << "A  " << pip::pointInPolygon(falcon, a) << '\n';
    std::cout << "B  " << pip::pointInPolygon(falcon, b) << '\n';
    std::cout << "C  " << pip::pointInPolygon(falcon, c) << '\n';
    return 0;
}
```

```text
A  true
B  false
C  true
```

## Tests

[PointInPolygonTests.cpp](test/PointInPolygonTests.cpp) checks **403,272 points** on six polygons in both winding directions. Select a detail to see the full polygon and the results. Filled dots are inside. Orange rings are outside.

<p align="center">
  <a href="test/README.md#koch-snowflake"><img src="pictures/test-snowflake.png" width="31%" alt="Small branches on the inclined snowflake" title="Koch snowflake · 28,224 points"></a>
  <a href="test/README.md#hilbert-strip"><img src="pictures/test-hilbert.png" width="31%" alt="Narrow gaps between bends of the Hilbert strip" title="Hilbert strip · 65,536 points"></a>
  <a href="test/README.md#eight-turns-of-a-spiral"><img src="pictures/test-spiral.png" width="31%" alt="Successive turns of the spiral" title="Spiral · 30,976 points"></a>
  <br>
  <a href="test/README.md#gear-with-64-teeth"><img src="pictures/test-gear.png" width="31%" alt="Tooth tips on a vertical gear" title="Gear · 65,536 points"></a>
  <a href="test/README.md#maze-with-32-walls"><img src="pictures/test-maze.png" width="31%" alt="Passages between the walls of the inclined maze" title="Maze · 33,000 points"></a>
  <a href="test/README.md#falcon-outline"><img src="pictures/test-falcon.png" width="31%" alt="Points above and below the falcon’s beak" title="Falcon · 180,000 points"></a>
</p>

[Run the seven default tests](test/README.md#run-the-tests) with a C++17 compiler. Add `--stress` for all six illustrated cases. [View results](test/README.md#results).

## Geometry and precision

[Robust calculations for 3D polygons](math/README.md) explains how the code handles rounding, thin faces and nearly parallel lines. Explore the [illustrated examples](math/Examples.md), rotate them in the [offline viewer](math/Explore.html) or [run the 58 math tests](math/README.md#run-the-math-tests).

[![The six lines of Expansion::addProduct in ink beside a hand-drawn polyhedron and compass arcs.](pictures/precision.png)](PointInPolygon.h#L334-L339)
*The underlined `std::fma` recovers the part of `x * y` lost to rounding. [See the test](math/MathTests.cpp#L623).*

## References

- [Adaptive Precision Floating-Point Arithmetic](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf) by Jonathan Richard Shewchuk (1997)
- [The shortest line between two lines in 3D](https://paulbourke.net/geometry/pointlineplane/) by Paul Bourke
- [Calculating a surface normal with Newell's method](https://www.khronos.org/opengl/wiki/Calculating_a_Surface_Normal) on the OpenGL Wiki

## License

This software is released under the [MIT License](LICENSE).
