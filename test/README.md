# Point in 3D polygon tests

**13 polygon tests and 59 [math tests](../math/README.md) passed** on Windows with MSVC in C++17 mode, including the stress tests. The six figures below show the answers from [PointInPolygon.h](../PointInPolygon.h) for **403,272 points**. Each point was tested with the vertices in both orders.

[Run the tests](#run-the-tests) · [Results](#results) · [What the tests check](#what-the-tests-check)

## Koch snowflake

Start with an equilateral triangle. Replace the middle third of each edge with two sides of a smaller triangle pointing outwards. After five rounds, the outline has **3,072 vertices**. All points lie in the inclined plane `x + y + z = 243`.

![A Koch snowflake with 15,388 points inside and 12,836 outside. Two enlargements show the tip and the gap between branches.](pictures/snowflake.png)
*Read each close-up from the centre of the marks. A filled dot is inside and an orange ring is outside. The blue line traces the polygon. The close-ups enlarge the same samples as the full view.*

Look at the second close-up. Near the tip of a branch, a single filled dot sits between orange rings in the same row. The test checks each dot individually, so a missed tip cannot be hidden by a correct total.

## Results

| Polygon | Vertices | Grid | Inside | Outside |
| --- | ---: | ---: | ---: | ---: |
| [Koch snowflake](#koch-snowflake) | 3,072 | 168 × 168 | 15,388 | 12,836 |
| [Hilbert strip](#hilbert-strip) | 1,640 | 256 × 256 | 49,104 | 16,432 |
| [Eight turns of a spiral](#eight-turns-of-a-spiral) | 1,538 | 176 × 176 | 12,687 | 18,289 |
| [Gear with 64 teeth](#gear-with-64-teeth) | 256 | 256 × 256 | 34,616 | 30,920 |
| [Maze with 32 walls](#maze-with-32-walls) | 132 | 330 × 100 | 20,584 | 12,416 |
| [Falcon outline](#falcon-outline) | 87 | 450 × 400 | 53,257 | 126,743 |
| **Total** | | **403,272 points** | **185,636** | **217,636** |

### How the answers are checked

[PointInPolygonTests.cpp](PointInPolygonTests.cpp) calls `pip::pointInPolygon()` on the original 3D polygon. A separate calculation, `insideByWinding()`, looks at a flat view of the same face and counts upward and downward crossings with opposite signs. A nonzero total means the contour winds around the point.

For each point the two methods must agree. The test then reverses the vertex order and checks the 3D result again. That gives **806,544 calls** across the six grids. Each grid must also reproduce the inside count in the table.

The test fails if a grid point falls exactly on the outline. The [usage example](../README.md#usage) shows how to check a point on an edge separately.

## Run the tests

Start in the repository root with a C++17 compiler. The first run checks seven small cases. The second repeats them and adds all six figures. The tests build five polygons in memory and read the falcon from [falcon.obj](falcon.obj).

**Windows · Visual Studio Developer PowerShell**

```powershell
Set-Location test
cl /std:c++17 /EHsc /O2 /fp:precise PointInPolygonTests.cpp
.\PointInPolygonTests.exe
.\PointInPolygonTests.exe --stress
```

**Linux or macOS**

```sh
cd test
c++ -std=c++17 -O2 PointInPolygonTests.cpp -o PointInPolygonTests
./PointInPolygonTests
./PointInPolygonTests --stress
```

The last line should read `7 passed, 0 failed` or `13 passed, 0 failed` with `--stress`. [Run the 59 math tests separately](../math/README.md#run-the-math-tests). Keep the default floating-point rounding mode and avoid fast-math options.

## Hilbert strip

The centreline visits all 1,024 positions of a 32 × 32 grid. Following one side out and the other back gives a single polygon with **1,640 vertices**. The strip is ¾ of a unit wide. Adjacent runs leave a gap of just ¼ of a unit.

![A continuous strip folded around a Hilbert curve. Enlargements show two bends and the narrow channels at the centre.](pictures/hilbert.png)
*The grid spacing is ⅛ of a unit. Across a straight run you can count six filled dots followed by two orange rings in the gap.*

## Eight turns of a spiral

The inner edge starts two units from the centre and moves out one unit per turn. The outer edge follows it at a radial offset of ⅝ of a unit. Each edge has 96 segments per turn, giving **1,538 vertices** including the two ends of each edge.

![An eight-turn spiral with the two ends enlarged. Orange rings continue through the narrow gap between successive turns.](pictures/spiral.png)
*The empty centre connects to the outside through a winding passage. Follow the orange rings between the turns to see why the centre is outside.*

## Gear with 64 teeth

Every point on this face has `x = 5`. Projecting the gear onto the XY plane would flatten it to a line. The 3D routine gets the original vertices. The independent check uses the Z and Y coordinates.

![A vertical gear viewed along the X axis. Enlargements show the points near a tooth tip and between two teeth.](pictures/gear.png)
*Both close-ups show a change from inside to outside. One follows a tooth out to its tip. The other looks into the gap at the root.*

## Maze with 32 walls

A line across the middle of the maze meets **66 edges**. Each of the 32 walls contributes two, and the outer sides add two more. The test places the maze near `(1,000,000, −1,000,000, 500,000)` in the plane `z = x − 500,000`.

![An inclined maze in XY projection. The two close-ups show the three rows of points that fit past the ends of alternating walls.](pictures/maze.png)
*The view uses the XY coordinates. Each wall takes up four columns and stops three rows short of the opposite side.*

You can check the result by hand. Start with 330 × 100 points. Each wall removes 4 × 97 points. That leaves **33,000 − 32 × 4 × 97 = 20,584** inside.

## Falcon outline

The face in [falcon.obj](falcon.obj) ends where it starts. The test keeps that repeated point in the input so the routine sees all 88 entries. The 87 distinct vertices lie in the plane `z = 12.446`.

![The falcon and its 180,000 sample points. The close-ups show a small notch under the beak and the space between the feet.](pictures/falcon.png)
*At the beak, a single outside point sits between two inside points in the same row. The [worked example](../README.md#practical-example-test-points-on-a-falcon) gives the coordinates and the three calls.*

## What the tests check

The seven default cases run without an OBJ file. Here `ε` is the default distance tolerance of `1e-6` model units.

| Case | What would go wrong |
| --- | --- |
| [U-shaped polygon](../README.md#how-it-works) | Treating any crossing as a hit would put the gap inside the U. |
| Near a corner | Two points at `x = ±ε/2` near the corner could get the same answer. |
| Short edge | Ignoring an edge shorter than the tolerance could remove a real crossing. |
| Small inclined face | Rounding near coordinates of one million could hide a face only 0.0001 units high. |
| Shallow line intersection | Reversing a million-unit edge could move the computed intersection. |
| Nearly parallel triangle edge | Missing a shallow crossing could put an interior point outside. |
| Parallel lines and a shared origin | Parallel lines and a zero direction must fail. Two perpendicular lines through the same origin must give two zero parameters. |

[Back to Point in 3D polygon](../README.md)
