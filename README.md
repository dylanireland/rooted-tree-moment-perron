# Moment and Perron value of rooted trees: a conjecture of Ciardo and the sharp bound

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07629](https://hexagonmath.org/2612.07629).

How heavy is a tree if one looks at it from one of its points? L. Ciardo compared two answers to this question
[1] and conjectured that their quotient grows at most like the logarithm of the number of points. The paper in
this repository, [paper.tex](paper.tex), shows that this is false. The quotient can grow like the square root,
and the paper finds the best possible bound.

## Two numbers for a tree

A tree is a connected network without closed loops. Choose one of its points as the root.

The moment: for every other point let d be the number of steps to the root, and add up the numbers 2d - 1.

The Perron value: write down a table with a row and a column for every point. The entry for two points is the
number of points that their ways to the root have in common, with both ends counted. The Perron value is the
largest eigenvalue of this table, the largest factor by which it stretches a list of numbers.

For example, take a chain of five points a2, a1, r, b1, b2 with the root r in the middle. The moment is
1 + 3 + 1 + 3 = 8, the Perron value is 7.184..., and the table is

| | r | a1 | a2 | b1 | b2 |
| --- | --- | --- | --- | --- | --- |
| r | 1 | 1 | 1 | 1 | 1 |
| a1 | 1 | 2 | 2 | 1 | 1 |
| a2 | 1 | 2 | 3 | 1 | 1 |
| b1 | 1 | 1 | 1 | 2 | 2 |
| b2 | 1 | 1 | 1 | 2 | 3 |

The moment comes from the study of random walks on trees [2], and the Perron value from the question how well a
network is connected [4].

## The answer

Take l chains with l points each and tie one end of each of them to the root. This tree has n = l^2 + 1 points,
its moment is l^3, and its Perron value is at most (3 l^2 + l + 2)/2, because no row of the table has a larger
sum. So the quotient is at least l/2, which is half the square root of n - 1. For l = 160 there are 25601 points,
the quotient is 118.15..., and the logarithm of n is only 10.15...

For every tree with n points, n at least 2,

    moment  <  C sqrt(n - 1) (Perron value),      C = 0.82516...

and no smaller constant will do. Here C is the largest value of sqrt(y^3 cot y) for y between 0 and pi/2. The
trees that come close to the bound consist of about 0.404 l chains of length l.

This follows from an exact result. If some chains of equal length are tied together at the root, then no other
tree with the same number of points and the same moment has such a small Perron value.

## The idea of the proof

The proof goes through the tree from the tips to the root. At every point, the part of the tree that hangs behind
it acts on the rest like a chain of a certain length, which does not have to be a whole number. For a chain this
is its true length. The main step compares this length with the number of connections and the moment of the part.
For this, one connection is made longer little by little, from 0 to 1, and a differential equation shows what
happens on the way.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program starts from the table above. It checks the counterexample for l up to 160 and the bounds
for each of the 7812 rooted trees with 2 to 12 points. The tests of the main bound use whole numbers and
fractions, so nothing is rounded.

    python3 second_check.py

This takes about half a minute, shares no code with the first program, and follows the proof. It also finds the
largest quotient among all trees with n points for n up to 24, without a list of the trees. The numbers for n up
to 19 are in [table.json](table.json). Both programs run on GitHub after every change. They only cover small
cases. That the bound holds for every n rests on the proof, which does not use them.

## Earlier work

- L. Ciardo, G. Dahl and S. Kirkland [2] introduced the moment. They used it to compute Kemeny's constant, a
  number that says how long a random walk takes to reach a random point.
- Ciardo [1] proved that the quotient of moment and Perron value is less than 4n/7 and found trees for which it
  grows like the logarithm of n. The conjecture is the last statement of that paper (Conjecture 5.9).
- S. Kirkland and Z. Zeng [3] proved the formula for Kemeny's constant of a tree that is used in the last part of
  the paper. It gives the bound C sqrt(n - 1) (Perron value) for Kemeny's constant, too.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

Which tree with n points has the largest quotient? For every n up to 30 it is a single tree: chains that are tied
together at the root and whose lengths differ by at most 1. Is this so for every n? The command
`python3 second_check.py 30` repeats this search in a few minutes.

## References

1. L. Ciardo, [Perron value and moment of rooted trees](https://arxiv.org/abs/2105.03466), *Linear Algebra and
   its Applications* 635 (2022), 69-94.
2. L. Ciardo, G. Dahl and S. Kirkland, [On Kemeny's constant for trees with fixed order and
   diameter](https://arxiv.org/abs/2003.08286), *Linear and Multilinear Algebra* 70 (2022), 2331-2353.
3. S. Kirkland and Z. Zeng, [Kemeny's constant and an analogue of Braess' paradox for
   trees](https://doi.org/10.13001/1081-3810.3222), *Electronic Journal of Linear Algebra* 31 (2016), 444-464.
4. S. Kirkland, M. Neumann and B. L. Shader, [Characteristic vertices of weighted trees via Perron
   values](https://doi.org/10.1080/03081089608818448), *Linear and Multilinear Algebra* 40 (1996), 311-325.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
