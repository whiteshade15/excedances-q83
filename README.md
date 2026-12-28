# Excedances of graph-supported permutations: order-independence at every value of t

**Question 8.3 of Yaqubi and Mirzavaziri has a positive answer.** For every complex number t0 other than 0, 1
and -1, the polynomial E_{G,<}(x, 1, t0) is independent of the order exactly when every block of G is complete. The
zeros of the Eulerian polynomials, such as -2 + sqrt(3), need no special treatment.

Cyrus White (whiteshade15), December 2026. Found and written with an AI assistant (Claude); checked by a second,
separate AI agent with its own code. Not refereed by a human mathematician.

Statuses: [P] proved here (proof below and/or script), [C] quoted from a source that was read, [S] not checked by us.

## Setting
[C] D. Yaqubi, M. Mirzavaziri, *Excedances of graph-supported permutations and the order of the vertices*,
arXiv:2612.39302v1 (23 December 2026; Sections 1-4, 7 and 8 read). G is a finite simple graph with a linear order <
on its n vertices. A permutation s of V is supported by G if s(v) = v or {v, s(v)} is an edge, for every v. With cyc
the number of cycles (fixed points included), fix the number of fixed points and exc the number of v with v < s(v),

    E_{G,<}(x, y, t) = sum over supported s of x^cyc(s) y^fix(s) t^exc(s).

An arc v -> s(v) is ascending if v < s(v). A specialization is order-independent if it is the same for all n! orders.

[C] Their results: E_{G,<}(x, y, t) is order-independent iff every block of G is complete, and for positive real
t0 != 1 a single value already detects this (Theorem 4.3); at t = -1 the answer changes: blocks complete or odd
cycles (Theorem 7.3); and (Proposition 8.2, paraphrased) for real t0 not in {0, 1} *which is not a zero of any Eulerian polynomial
A_m*, E_{G,<}(x, 1, t0) is order-independent iff every block is complete. They ask:

> Question 8.3. Does the conclusion of Proposition 8.2 remain true when t0 != -1 is a zero of an Eulerian polynomial,
> for instance for t0 = -2 + sqrt(3), a zero of A_3?

## Result
**Theorem [P].** Let G be a graph and let t0 be a complex number other than 0, 1 and -1. Then E_{G,<}(x, 1, t0), a
polynomial in x, is order-independent if and only if every block of G is complete. The same holds for
E_{G,<}(x, y0, t0) for any fixed complex y0 != 0.

So Question 8.3 has the answer yes, whatever the zero of an Eulerian polynomial (no property of these zeros is used).
The three excluded values are genuine exceptions: at t0 = 0 the polynomial is (xy)^n and at t0 = 1 it does not see
the order, for every graph; t0 = -1 is their Theorem 7.3 (odd cycles are exceptions).

## Proof
One direction is their Proposition 3.2 [C] (complete blocks give order-independence of the whole polynomial).

Suppose some block of G is not complete. By their Lemma 4.2 [C] there are vertices a, b, c with ab, bc edges, ac not
an edge, and a cycle of G through the path a b c. Let d be the distance in G - b, so d(c, a) is finite, and let
k = d(c, a) + 2 >= 4; k is the smallest length of a cycle containing the path a b c. For i = 1, ..., k-3 let
L_i = {v : d(c, v) = i} (the levels); a, b, c are in none of them.

*The order.* Put a, b, c lowest (in some arrangement w of the three letters, written from lowest to highest). Above
them put the levels as blocks, in the order L_2, L_1, L_4, L_3, ... (each odd level just above the next even level;
if k-3 is odd the last level comes last), in any order inside a level; then all remaining vertices in any order.
Call this order <_w and write E_w = E_{G,<_w}.

*The identity.* [C] Their Lemma 4.1: the three vertices being consecutive,

    E_abc - E_bac - E_cab + E_cba = (t-1)^2 * sum over s in T of x^cyc(s) y^fix(s) t^e(s),

where T is the set of supported s having a -> b -> c or c -> b -> a inside one of its cycles, and e(s) is the number
of ascending arcs of s other than these two arcs (it does not depend on w).

*The top coefficient.* For s in T, the cycle through a, b, c has length at least k, so cyc(s) <= n-k+1, with equality
exactly when that cycle has length k and all other vertices are fixed (then fix(s) = n-k). Such a cycle is
a -> b -> c -> v_1 -> ... -> v_{k-3} -> a or its reverse, where c, v_1, ..., v_{k-3}, a is a shortest path from c to
a in G - b; hence v_i lies in L_i. In the first direction the arcs other than a -> b -> c are: c -> v_1, ascending;
v_i -> v_{i+1} for i = 1..k-4, ascending exactly when L_i is placed below L_{i+1}, that is when i is even; and
v_{k-3} -> a, descending. So e = 1 + floor((k-4)/2) = floor((k-2)/2) for every such cycle. In the reverse direction
a -> v_{k-3} is ascending, v_{i+1} -> v_i is ascending exactly when i is odd, and v_1 -> c is descending, so the
number is k-2-e. With N >= 1 the number of shortest paths from c to a in G - b, the coefficient of x^(n-k+1) in the
alternating sum is (t-1)^2 * y^(n-k) * N * (t^e + t^(k-2-e)), that is

    k even:  2N (t-1)^2 y^(n-k) t^((k-2)/2),        k odd:  N (t-1)^2 y^(n-k) t^((k-3)/2) (1 + t).

At y = y0 != 0 and t = t0 not in {0, 1, -1} this is nonzero. So the four polynomials E_w(x, y0, t0) are not all
equal. QED.

*Remarks.* (1) For any order of the levels the same computation gives N (t^e + t^(k-2-e)) with e - 1 the number of
i such that L_i is below L_{i+1}; the increasing order gives N t (t^(k-4) + 1). (2) The authors average the identity
over all orders of the other vertices; the average of t^e over a cycle is t A_{k-3}(t)/(k-3)!, which vanishes at a
zero of A_{k-3}. Choosing one order instead of averaging removes the Eulerian polynomial. (3) At t = -1 the
coefficient vanishes exactly when k is odd, in agreement with the role of odd cycles in their Theorem 7.3.

## Checks
* [P] `python3 verify.py 7` (needs networkx for the list of graphs; `exc.py` computes E exactly with integer
  polynomials): for every connected graph with at most 7 vertices having a non-complete block and every triple
  (a, b, c) as above, the coefficient of x^(n-k+1) of E_abc - E_bac - E_cab + E_cba equals
  (t-1)^2 N (t^e + t^(k-2-e)) as a polynomial in t, both for the order of the proof and for the increasing order of
  the levels, with random order inside the levels. Expected last line ends with `ALL OK` (output in `verify7.out`: 898 graphs, 43124 checks;
  `python3 verify.py 6` takes a few seconds: 104 graphs, 3120 checks).
* [P] `python3 atlas.py 6`: exhaustive test over all orders of all 141 connected graphs with 3 to 6 vertices, with t
  reduced modulo t+1, A_3 = t^2+4t+1, t^2+10t+1 (a factor of A_4) and A_5 (that is, in Q[t]/(A_5)). Order-independent graphs that are not
  block graphs: only at t = -1 (two of them, with blocks complete or odd cycles); none at the other zeros.
  `exc.py` has self-tests (Eulerian numbers for K_4, the 4-cycle example of the paper).

## Scope and caveats
* The proof rests on Proposition 3.2, Lemma 4.1 and Lemma 4.2 of the paper (a five-day-old preprint). Their proofs
  are a few lines each and were re-derived by the reviewer; the scripts test the resulting formula on small graphs.
* The reviewer (a separate AI agent, own brute-force code, no shared code) found no error, reproduced the examples
  of the paper, checked the formula on all connected graphs with at most 6 vertices and on larger named graphs
  (C_6 to C_10, theta graphs, K_{3,3}, Petersen, cube), found no order-independent graph with a non-complete block
  at the zeros of A_3, A_4, A_5 among all graphs with at most 7 vertices, and proposed the balanced order of the
  levels, which removed the exclusion of the roots of unity of even order from our first version.
* The argument is short; the authors may already know it. We searched arXiv and OpenAlex for follow-ups (28 December
  2026) and found none. We may have missed some.
* Not addressed: the other questions (8.4, 8.5) of the paper.
