# How many routes through a material can four X-rays hide?

A porous layer needs a connected route through its pores to carry fluid across it. Knowing which routes survive the loss of a few pores would say more than knowing the fraction of the layer that is empty. This project asks how much of that connectivity can go undetected by an idealized scan. The number of disjoint routes measures resilience to local blockage in this grid model. Actual permeability also depends on pore size, shape and other physics. A study of Berea sandstone illustrates why connectivity matters when assessing reconstructions. [Sandstone reconstruction study](https://www.sciencedirect.com/science/article/abs/pii/S0378437198006074)

## What exactly is the claim?

Two binary pore maps can have identical open-pixel counts on every row, column and diagonal in both directions, even when one has no left-to-right passage and the other has more disjoint passages than half its width. Passages use edge-sharing open pixels and disjoint passages share no pixels. The project proves this first happens at side length seven and that the fraction of the width hidden this way approaches one as the side length grows.

## Who could use the answer?

Researchers reconstructing porous materials from a few X-ray views can use the paired maps to test software that reports through-paths. A program that infers a unique connectivity answer from these four scans must give the wrong answer on at least one map.

## What could a stranger do today to test it?

Use the two 7 × 7 grids below. Count the open pixels along the 40 scan lines in each grid, trace the four numbered paths on the left, then follow the closed X barrier from top to bottom on the right. That checks the existence claim with pencil and paper. Minimality at seven and the limit for large grids have separate arguments below.

## The strict-majority proof

Represent a sheet by an n-by-n binary grid. Open pixels share a passage when they meet along an edge. A scan records the count of open pixels on **every individual line** in each of four directions, along rows, columns, rising diagonals and falling diagonals. Two sheets match if every corresponding count agrees.

**Seven is the smallest side length for which four matching scans can hide more than half the sheet's width in mutually pixel-disjoint passages.** Here is a pair. On the left, each digit traces one passage. On the right, X marks a closed barrier. A # is an additional open pixel and a dot is an additional closed pixel.

```text
four passages    no passage
11111.#          ##X####
22..111          ##X###.
.222222          ###X###
33...33          #.#X#.#
#33333.          ###X###
444..##          .###X##
#.44444          ####X##
```

Each digit connects the left edge to the right by edge-sharing steps. The four paths share no pixel. The middle column has only four open pixels, so any fifth path is impossible in this sheet. In the other sheet, the X in each row touches the X in the next row along an edge or a corner. An edge-sharing open passage cannot cross that closed top-to-bottom barrier.

The two sheets give exactly the same 40 measurements. With coordinates starting at the upper left, the common counts are

| Lines, in order | Open-pixel counts |
| --- | --- |
| Rows, top to bottom | 6 5 6 4 6 5 6 |
| Columns, left to right | 6 6 5 4 5 6 6 |
| Diagonals, increasing x − y | 1 1 3 4 3 4 6 4 3 4 3 1 1 |
| Diagonals, increasing x + y | 1 2 2 3 4 4 6 4 4 3 2 2 1 |

Write H(n) for the maximum number of disjoint routes in one n-by-n sheet whose scans also describe a blocked sheet. We also prove **H(n)/n tends to 1**. For every sufficiently large n an explicit pair hides at least n − O(√n) disjoint routes. The trick is to arrange scan-preserving switches so their closed pixels form a barrier in one sheet and are widely separated in the other. [General construction and proof](asymptotic.md)

The theorem extends to fixed finite sets of rational lattice directions and yields a sharp asymptotic contrast in resistor-network conductance at fixed pore fraction. A separate pilot tests how often four ideal views determine left-to-right connectivity on 192 windows from one measured sandstone volume. [Transport theorem and publication context](publication-context.md) · [Sandstone pilot and reproducible results](pilot/README.md)

Four-direction image ambiguity and constructions of images with identical line sums have an established literature. Our metric counts how many disjoint routes can disappear among images consistent with a scan. Priority for these extremal results remains unverified. [Hajdu and Tijdeman, *Algebraic aspects of discrete tomography*](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf)

## Exact results through side seven

| Side length n | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| H(n) | 0 | 0 | 0 | 1 | 2 | 3 | 4 |

At side six, only 876 nonzero signed differences between binary sheets preserve every scan count, counting the two orientations separately. Every blocked sheet contains a closed top-to-bottom barrier from which repeated sites and shortcuts can be removed. There are 4,286 such paths at side six. For each compatible difference and barrier, open every remaining common pixel in both sheets. The barrier remains closed in one sheet, while adding open pixels can only help the other. This reduces the search to 355,108 compatible pairs of differences and barriers. Three is the largest route count. [Side-six enumeration and completeness argument](check_six.py)

At side seven, testing whether five routes are possible leaves 50,224 eligible signed differences and 86,963 possible barriers. A five-route sheet must have at least five open pixels in each column and on each barrier. Only 8,508 candidates survive the implemented barrier and column checks. Computing the minimum open-pixel cost of a top-to-bottom barrier in each rules out five. The small diagram alone proves the original existence claim. [Side-seven upper-bound verifier](check_seven.cpp)

### Earlier enumeration through side five

An exhaustive check gives the following counts. A mixed signature is a set of line sums shared by a sheet with a route and a sheet without one.

| Side length | Sheets checked | Distinct scan signatures | Mixed signatures | Most disjoint routes hidden from a blocked sheet |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 0 | 0 |
| 2 | 16 | 16 | 0 | 0 |
| 3 | 512 | 512 | 0 | 0 |
| 4 | 65,536 | 65,280 | 48 | 1 |

At side length 5 we found this pair. Each `#` is an open pore. The two sheets agree on all 28 line counts.

```text
two routes       no route
###..            ##.#.
#.###            ####.
##...            #...#
.#.##            .##.#
.###.            .###.
```

The upper route in the first sheet follows the first row to column 3 and the second row to the right edge. The lower route starts in row 3, follows column 2 down to the last row, then turns up in column 4 and exits through row 4. The last column has just two open pixels, so two is also an upper bound for this sheet. The script independently verifies the result by finding the smallest number of pixels whose deletion blocks all routes. The vertex form of Menger's theorem identifies this minimum with the maximum number of mutually disjoint routes, including distinct endpoints.

Two routes is also the **optimum over all side-5 pairs**. We enumerated all 737,280 unordered pairs of distinct side-5 sheets with matching scans. Exactly 140,494 of those pairs disagree on whether a route exists. None hides three routes.

To check completeness, view the 28 line counts as a linear map on 25 pixel values. Its incidence matrix has rank 21 modulo two, which gives a rational rank of at least 21 because a 21-by-21 minor has odd determinant. Four translated copies of a signed four-by-four pattern in the script have zero line counts. Each copy has an entry of magnitude one at a pixel where the other three vanish. They are independent and span the rational nullspace. Every difference between two binary sheets is therefore a unique combination of the four patterns. Its coefficients belong to {−1, 0, 1}, as can be read at those four pixels. For each such combination with entries of magnitude at most one, the nonzero pixels prescribe the two sheets there. Every subset of the remaining pixels gives a possible common background. The script checks them all, counting each unordered pair once.

**These four scans can hide two-fifths of the maximum possible number of disjoint routes at arbitrarily large sizes.** Replace every pixel above with a k-by-k block of the same value. An original pixel at coordinates (x, y) contributes one pixel at (kx + u, ky + v) for each fixed offset with 0 ≤ u, v < k. Each of these scaled, shifted copies still has identical corresponding line counts in the two sheets. Adding the copies preserves the equality. Any crossing in the enlarged blocked sheet would project to a walk across the original blocked sheet, which is impossible.

Each of the two original routes expands into k disjoint routes. In a straight block, run the k paths parallel. At a right-angle turn, connect the entry edge to the exit edge with k nested paths. For example, between the left and bottom edges, start in row j, turn downward in column k − 1 − j, and end on the bottom edge, using coordinates from zero. Rotations and reflections cover the other turns. All k positions on each joined edge line up, and the two original routes use disjoint blocks. Thus a sheet of side 5k has at least 2k disjoint routes, while its scan also describes a blocked sheet.

## Reproduce and extend

From the project root run

```sh
python3 -B math/check_tomography.py
python3 -B math/check_six.py
c++ -std=c++20 -O3 math/check_seven.cpp -o /tmp/ai_conjectures_check_seven
/tmp/ai_conjectures_check_seven
python3 -B math/check_construction.py
```

The earlier verifier uses ordinary left-right reachability and explicit vertex deletion on small sheets. The later verifiers use closed top-to-bottom barriers and the zero-sum switching patterns. The sparse construction check compares all line sums and tests the spacing bound directly on a much larger grid.

**Remaining question.** The construction gives an upper bound O(√n) on the deficit n − H(n). How does that deficit grow? In particular, could a single constant bound it for every n? This is open in the project.
