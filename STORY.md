# Everything from nothing: an idea I had at 19, and what became of it

In 2010, in Oslo, I was 19 and finishing secondary school. I had an idea that felt too big to keep to myself.

It started from a single line of calculus: **∫ 0 dx = c**.

Integrate nothing and you get a constant. To me that looked like the one place in mathematics where something comes out of nothing. Then I kept going. Integrate the constant and you get a line. Integrate again and you get a square, then a cube. Zero, then a point, then one dimension, then two, then three. Add time and you have Minkowski's world, the four-dimensional spacetime we live in. I was convinced that was enough for a universe to exist.

So I thought creation might follow the same steps as integration, and that dimensions grew one at a time, each one the integral of the one before.

I wrote it up. I called it *The Intelligent Universe: Everything comes from nothing*, and I tried to get it published. It wasn't. Looking back, that was the right outcome. The paper had real enthusiasm and very little real physics.

## Coming back to it

Sixteen years later I took the paper out again. This time I asked for the kind of review a strict journal referee would write. It was hard to read:

- The constant in ∫ 0 dx = c is not *created* by the integral. It is the arbitrary constant you are allowed to add, and you have to put it in yourself.
- Integrating over and over in one variable doesn't add dimensions. It only makes higher powers of the same variable.
- Most of the equations didn't connect to anything you could measure.

The review did leave one thing standing. If you start from a single point instead of from zero, repeated integration really does build dimensions: 1, then x, then x²/2, then x³/6. These are the sizes of a point, a line segment, a triangle and a tetrahedron, each one dimension higher than the last. My 19-year-old intuition was right about the staircase. It was wrong about where the first step comes from. You can't get the point out of nothing; you have to start with it.

Real physicists also study whether the number of dimensions can change. In some approaches to quantum gravity, spacetime looks two-dimensional at the smallest scales and four-dimensional at large ones. My idea had a home after all; I just hadn't known where it was.

## Testing it properly

So I turned the idea into a question a computer can answer: **can a simple rule that starts from one point grow something that measures as three-dimensional, and then stops at three?**

I built that, working with an AI assistant to write and check the code. All of it is in this repository.

- **First, the measuring tools.** Before testing any idea, I checked that the code that measures dimension gets known answers right: grids from 1D to 4D, a fractal, random points in spacetime. It passed all 19 checks.
- **Then my original staircase, as a growth rule.** Glue each new point to an existing point, edge or triangle. This never produced three dimensions. Either everything ended up a few steps from everything else (infinite dimension), or the structure grew into a long, thick line (one dimension). Even forcing the steps 1 → 2 → 3 by hand didn't make the measured dimension follow. There seems to be a reason for this in graph theory: structures grown this way are always tree-like, and no tree-like structure can look like 3D space.
- **Then growth that can close loops,** joining old points together as well as adding new ones. In 2D this finally worked: flat, two-dimensional space grew. But only under exact conditions: exactly six triangles meeting at every point, and gaps filled before new spikes grow. In 3D, every version I tried either sealed itself into a small sphere or left almost every point on the surface.

## Where it stands

I haven't found the rule that grows our three-dimensional world from a single point, and it's possible nobody will find it this way. But the question is now precise, every result can be checked, and each failure says something specific about why three dimensions are hard to grow.

At 19, I thought the answer was one line of calculus. At 35, I know it's a research problem, and I'm finally working on it properly.
