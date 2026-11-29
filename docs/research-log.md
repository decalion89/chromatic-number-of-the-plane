# Hadwiger–Nelson: research log

> **About this file.** This is the project's chronological research log, kept as written:
> results, dead ends, corrections and retractions, in the order they happened. It was the
> project README until 25 September 2026. For a summary of what is established, see
> [`../README.md`](../README.md). Paths below are relative to the root of the
> repository, which held the project in `research/hadwiger-nelson/` until release 1.1.0.
>
> **Corrections.** Claims that later turned out wrong are kept where they were made. A
> correction made on the spot is marked **Corrected**, **Withdrawn** or **Retraction**, and
> the early ones are collected in "Corrections to my own claims, kept rather than edited
> away". These sections correct claims made further back: "A correction worth its own
> section: the gap is 10.8, not 700"; "Corrected: density was not the missing ingredient";
> "Two mistakes in the instrument, and what they were hiding"; "The null model was wrong
> twice, and the raw numbers say it better"; "Exoo–Ismailescu rebuilt, and the denominator
> that the project filtered out" (the multiquadratic claim of "Why every known
> construction stops at five"); "The circular gate: colourings through a real
> character" (the sampled cyclic gates); "Correction: `χ(ℚ(√3, √11)²) = 4` is Fischer's
> theorem (1994)" (the status entry below and "An open question closed"); "Pre-release
> audit (26 September)" (the whole-field results, the local colourings, the note, and the
> descriptions of the data and certificates); and "Citation audit (27 September)"
> (attributions and bibliographic data, corrected in place and listed there). The
> state of every result is given by the README and the notes, not by this log.

**How many colours does the plane need, so that no two points at distance exactly 1
share a colour?**

Posed around 1950. *Update, October 2026:* OpenAI proved χ(ℝ²) ≥ 6 in September 2026 (non-constructively), so
χ(ℝ²) ∈ {6, 7}; no explicit graph for six is known. The text below records the state when this log began: the
answer, written χ(ℝ²), was known only to lie in **{5, 6, 7}**.

| bound | value | who, when | how |
|---|---|---|---|
| lower | ≥ 4 | Nelson, 1950; L. and W. Moser, 1961 (Canad. Math. Bull. 4, 187–189) | the 7-vertex Moser spindle |
| lower | ≥ 5 | Aubrey de Grey, 2018 | a 1581-vertex unit-distance graph with no 4-colouring |
| lower | ≥ 5 | Jaan Parts, 2020 | the same, down to 509 vertices |
| upper | ≤ 7 | Isbell, 1950 | a hexagonal tiling of diameter just under 1 |

Nothing had moved since, until OpenAI's proof of September 2026.

## What this is

Lowering the upper bound to 6 would mean constructing a 6-colouring of the entire
plane — an infinite object, not something a search can produce. **Raising the lower
bound to 6 is different: it needs a single finite unit-distance graph with no proper
5-colouring.** That is a finite object. Finite objects can be searched for, and found
ones can be checked by anybody.

So that is the target here, and the whole package is built around making any claim
falsifiable by a stranger:

- coordinates are **exact** — elements of ℚ(√3, √11), never floating point, so
  "distance exactly 1" is a decidable predicate rather than a tolerance;
- colourability is decided by a **SAT solver**;
- results ship as **certificates**: a colouring re-checked against edges re-derived
  in O(n²) from the published coordinates, or a **DRAT proof verified by drat-trim**
  against a formula rebuilt from those same coordinates.

A certificate never asks you to trust this code. It asks you to run `drat-trim`.

## Status

**The machinery works and is validated. The open problem is not solved.** Concretely:

- ✅ χ(ℝ²) ≥ 4 reproduced from scratch and **machine-checked end to end** —
  `certificates/moser_spindle_no3coloring.json`, verified by drat-trim.
- ✅ The de Grey spindling argument is **automated**, and rediscovers the classic
  step unaided: given only a unit rhombus, it finds that 3 colours force the two far
  tips to match, spindles on that pair, and lands on the Moser spindle.
- ✅ A **three-copy pigeonhole variant** of the argument, which needs only a forced
  *disjunction* rather than a forced pair, implemented and validated.
- ✅ χ(ℝ²) ≥ 5 **reproduced and machine-verified.** de Grey's 1581-vertex graph
  was rebuilt from the published 39-point set S and its recipe; every count
  matches (39 → 397 → 1581, with exactly one coincident point). kissat 4.0.4
  returns UNSATISFIABLE for 4-colourability under two configurations, and
  **drat-trim verifies the proof**: `s VERIFIED`, 13 140 458 lemmas, 2 016 499 in
  core, 130 857 426 resolution steps, 522 s.
  `certificates/degrey_1581_no4coloring.json`.

  Exactly what is verified, stated precisely: *no proper 4-colouring of this
  graph assigns colours 0, 1, 2 to one pinned triangle.* One step remains outside
  the proof — a triangle's three vertices are pairwise adjacent, so any proper
  4-colouring gives them three distinct colours, and colours are interchangeable,
  so permuting them to read 0, 1, 2 loses nothing. Standard, and still not
  something drat-trim checked. The plain unbroken formula removes even that step
  and was still solving.

  > **Later.** That run was stopped after 110 minutes, on 19 September, to free
  > a core, without a verdict. The unpinned formula is unsolved here.

- ❌ χ(ℝ²) ≥ 6 — the actual goal. Not found.

- ✅ **An open question from the literature, closed: `χ(ℚ(√3, √11)²) = 4`.**
  `ℚ(√3, √11)` is the smallest field whose plane holds a Moser spindle, and
  the question of its chromatic number had stood since 2010.
  - Moorhouse (2010) left the value undetermined.
  - Madore (2015) proved `4 ≤ χ ≤ 5`.
  - Exoo–Ismailescu (2018) and Polymath16 asked whether a 5-chromatic
    unit-distance graph embeds there.
  - Voronov (Polymath16, 2021) wrote that `χ = 4` "seems likely" and that
    nobody had proved it.

  It does not. At a place over 2 the field is inert in `ℚ(i, √3, √11)`, so
  every unit vector reduces to a nonzero element of `𝔽₄`, and that residue is
  a 4-colouring of the whole plane. The 2-adic idea is Speyer's: in Polymath16
  (2018) he used it to colour the Moser ring. What is new is the extension to
  the whole plane. See *An open question closed* below and
  `tests/test_q311.py`.

  > **Corrected later.** K. G. Fischer had proved `χ(ℚ(√3, √11)²) = 4` in 1994;
  > see "Correction: `χ(ℚ(√3, √11)²) = 4` is Fischer's theorem (1994)". The
  > proof here is a short alternative.

- ✅ A **19-vertex, 33-edge graph with no 3-colouring**, drat-trim verified and
  **vertex-critical** — `certificates/genuine_pair_19_no3coloring.json`. Not a
  record; the Moser spindle reaches χ ≥ 4 on seven. What is new is that its
  forced pair is forced **only jointly** — neither leg is forced on its own, so
  there is no single target to spindle and the classical argument has nothing to
  grip. Built rather than found, over ℚ(√3,√11)(√v) with v = (−66 + 30√33)/256;
  that extension is forced, since v has a negative conjugate and every
  multiquadratic field is totally real.

- ✅ The **first graph here with no coset 5-colouring** — 15 313 vertices over
  ℚ(ζ₇), built from every modulus-one step of denominator ≤ 29. Every other
  construction in this package, de Grey's included, admits a colouring that is
  a homomorphism of the edge module to ℤ/5; this one admits none. It is
  nevertheless **3-chromatic**, because ζ₆ ∉ ℚ(ζ₇) and so it has no triangle.

- ✅ **Why the method stops at five, in one number.** Squeezing a pivot's circle
  into two colours gives every auxiliary that sees both colours the *same* list
  of size k−2, and that subgraph — the confined set — is measured
  **2-degenerate** at every size from 72 to 420 points. A 2-degenerate graph is
  not always 2-choosable (an odd cycle is not), which is what makes k = 4 work;
  it is always 3-choosable, which is what kills k = 5. The mechanism falls on
  the wrong side of that gap by exactly one.

- ✅ **A module where coset colourings are provably rigid at every large
  scale.** `ρ₇ = (1+4√−3)/7` and `ω` combine into `κ = ωρ₇ ≡ 1 (mod 5)`, an
  irrational rotation that every coset colouring is blind to. On the 803-type
  graph together with its `ρ₇`-images, **3 840 of 3 840** exact Stiemke
  certificates show that every colour class positively spans. From that:
  - **no twisted colouring** exists;
  - every coarse colouring is a coset colouring;
  - **rigidity propagates:** a colouring that is a coset colouring on a
    half-space, or on a large enough ball, is that coset colouring everywhere.

  Exoo–Ismailescu's graph sits inside the module, turned by 150°. See *κ, the
  rotation every coset colouring is blind to* and the sections after it.
  *Update:* nowhere-locally-coset colourings **do** exist there. A circular
  colouring through a character of order 280 is one, so the strong rigidity
  conjecture is false. It still colours Exoo–Ismailescu's pair alike. See
  *The circular gate*.
- ✅ **The circular gate.** Colourings `⌊5·frac(φ(x))⌋` through a real
  character `φ` generalise coset colourings, and a MILP finds them.
  - They 5-colour the blocked module `803 ∪ λ(803)`: exact check on a
    46 496-point graph. That search was futile from the start.
  - A 6-chromatic unit-distance graph needs a module with no such colouring.
  - If every finite set of unit vectors has such a colouring, then `χ(ℝ²) = 5`.

## Pressure, and why every k = 5 search was dead on arrival

Write **pressure(p)** for the least number of colours N(p) can be squeezed into,
over all k-colourings. `hn/forced.py` computes it in at most k incremental
solves, and two theorems make it the right invariant.

**A core of size r at p requires pressure(p) ≥ k − r.** Take a colouring
attaining the minimum: at least k − pressure(p) colours are free for p while
c(T) offers at most r values, so if k − pressure(p) > r, recolour p to a free
colour outside c(T). Properness at p asks only that its colour avoid c(N(p)), so
the colouring stays proper and T was not a core.

**A k-vertex-critical graph has no core of any size, at any vertex.** Colour
G − p with k−1 colours and give p the kth: p is then the *only* vertex carrying
it, so c(p) lies outside c(T) for every T at once. de Grey's G is
**not** 5-vertex-critical — and that claim, which this package leaned on
throughout, is **retracted**:

> **G − 1420 is still 5-chromatic.** Vertex 1420 has degree 4; removing it and
> asking for a 4-colouring with a triangle pinned to 0, 1, 2 comes back UNSAT —
> CaDiCaL in 1581 s, **and Glucose independently in 1900 s on a formula rebuilt
> from scratch.** A proper subgraph on 1580 vertices is already 5-chromatic.

What was offered as evidence before was *separability*, which is a
**consequence** of criticality rather than a proof of it — a consequence read
backwards. The warning sign was there: others have published 5-chromatic
unit-distance graphs of several hundred vertices.

The theorem is unaffected — a k-vertex-critical graph does have no core of any
size. It simply says nothing about G. What survives, because it was measured
rather than inferred: pressure exactly 2 at all 1581 vertices, no forced pair
in 29 930 queries, no forced-different non-edge in 40 539 pairs, and 1201
vertices not rainbow-forcing. **Those results stand and are now unexplained** —
criticality was the explanation, and it is gone.

Measured pressure at k = 5: **exactly 2 at all 1581 vertices of G**, the two
hubs of degree 60 included, in two seconds — and still 2 on every union tried,
up to 5533 vertices. So the smallest core available at five colours is **three**.

### The core condition is itself a pressure measurement

T is a core of p exactly when **min |c(N(p) ∪ T)| = k**. If some colouring left a
colour unused on both, recolouring p to it is proper and puts c(p) outside c(T);
conversely the colouring witnessing a failure leaves c(p) itself unused on both.
So cores can be *built forwards* instead of shrunk: ask whether a colouring
leaves the first colour free on N(p) ∪ T — by symmetry that is the whole question
— and either it proves T is a core or it hands back a colouring, and any vertex
carrying that colour elsewhere kills it when added. One solve per vertex added.

It reproduces the 19-vertex construction's pair in six solves, and it **fails** on
de Grey's G at k = 5, which is exactly what the criticality corollary demands.

### Where blocking stops

Every leg's conflict graph on the copies has maximum degree 2 — a point of a
circle is one apart from at most two points of that circle — so α ≥ m/3, and the
counting certificate Σ α(G_L) < m needs r·m/3 < m, hence **r ≤ 2**. The
19-vertex configuration sits exactly on that boundary: alphas [2, 3] against 6
copies, blocking by one.

So the two bounds meet. Pressure 2 puts every core at five colours at three or
more; counting blocks only up to two.

**A core of three can still be blocked, by misalignment.** Rotations alone never
manage it — searched exhaustively over every N ≤ 30 and every triple of angles on
the Nth roots of unity, an escape always exists, while the same search finds 298
blocking *pairs*. Reflections break it, because each leg picks up its **own**
angle in the cross-orbit conflicts: 27 344 configurations block. The smallest is
N = 3, three legs at d² = 1/3, six copies over ℚ(√3) — alphas [2,2,2] against 6
copies, exactly the counting floor, so counting says nothing while SAT and a
brute force over all 3⁶ choices agree that it blocks.

**And three is the only size that blocks at all.** Four, five and six legs were
searched the same way — forty thousand random (N, angles, shifts) draws apiece —
and not one blocks, while three blocks on the fifth draw. The counting slack says
why: with each conflict graph of maximum degree 2 the independent sets available
total r·m/3, which at r = 3 is exactly the copy count, the knife edge where
overlap can still decide the question, and at r = 4 is a third more room than
there are copies to place.

Put beside the pressure bound this **pins the size exactly**. A core of r needs
pressure ≥ k − r, so pressure 2 at five colours forces r ≥ 3; blocking forces
r ≤ 3. Any configuration that could give χ(ℝ²) ≥ 6 through a pivot and its
isometries has a core of **exactly three**, with its legs' radii and angles
matching one of the 27 344 blocking patterns. That is a far smaller target than
"a forced pair somewhere".

What is missing is the core itself, not the block.

### The machine that makes pressure, taken apart

Exactly one configuration in this package reaches pressure 3, and it is worth
naming rather than measuring. Delete everything from Sa that can go while the
pivot's neighbourhood still refuses to be squeezed into two colours, and
**47 vertices** survive — `certificates/pressure3_witness_47.json`:

- the pivot;
- its circle of 30, which splits into **five hexagons** — the 60° orbits, as the
  bipartiteness argument requires — each with exactly two alternating
  2-colourings, so five independent orientation bits;
- **sixteen** further points, at d² = 1/3, (7 ± √33)/6 and (3 ± √33)/6, each
  adjacent to exactly two circle points — and in all sixteen cases those two lie
  in **different** hexagons, so each one reads the relative orientation of a pair
  of them.

  > **Corrected later** (pre-release audit, 26 September). The last pair is
  > (9 ± √33)/6; (3 − √33)/6 is negative. Exactly: 1/3 and (7 − √33)/6 five
  > times each, (7 + √33)/6, (9 − √33)/6 and (9 + √33)/6 twice each.

Squeeze the circle into two colours. Every one of the sixteen that sees two
differently-coloured circle points is barred from both, so it is confined to the
remaining **k − 2**. And the sixteen among themselves form a 16-vertex, 27-edge
unit-distance graph that is 3-chromatic and **not bipartite**: an odd cycle.

**The mechanism is list colouring.** Squeezing the circle into two colours hands
each auxiliary point a *list* — the colours its circle neighbours leave it. Two
differently-coloured neighbours give a list of k − 2; two of the same colour give
k − 1. The auxiliary graph never faces one palette; it faces a list assignment,
and the squeeze is refused exactly when that assignment admits no proper
colouring. Over all 32 orientations:

| | lists | refused |
|---|---|---|
| k = 4 | sizes 2 and 3 | **32 of 32** → pressure 3 |
| k = 5 | sizes 3 and 4 | **0 of 32** → pressure 2 |

The odd cycle is the special case where every list is the same pair, and it is
load-bearing where it applies — deleting three of the sixteen makes their graph
bipartite and the pressure drops from 3 to 2 at once. But it covers only half the
orientations. In the other sixteen the confined set *is* bipartite, and the
minimal refusal there is 22 vertices using **eleven** auxiliaries of which only
six are confined; the other five carry lists of size 3 and sit at d² = 1/3. A
frame with only "confined" and "free" in it cannot express that. Lists can.

### de Grey's forcing, rebuilt from one angle — and a 127-vertex gadget

Three hexagon offsets suffice where de Grey uses five. Put hexagons at
**0, θ/2 and θ** on the pivot's unit circle, with cos θ = 5/6, and take as
auxiliaries every **u + v** with u, v in different hexagons — which is every
auxiliary there is, since a point one away from u and v is the pivot reflected
across the chord uv, i.e. u + v. That is 127 points and 528 edges over
ℚ(√3, √11), and it measures **pressure 3 at four colours** — a core of one is
possible, the classical spindle regime — and pressure 2 at five.
`certificates/three_hexagon_pressure3.json`.

### The hexagons are generated by the Moser angle

Reading the offsets off the witness, the five hexagons sit at

> **0, ±θ/2, ±(60° − θ)** modulo 60°, where **cos θ = 5/6**

and cos θ = 5/6 is the Moser rotation itself: the chord it subtends on the unit
circle squares to 2 − 2cos θ = **1/3**, the split-prime quotient at 3 in
ℚ(√−11) that the spindle's angle turned out to be. Verified in the field rather
than in degrees — the cosines between hexagon 0 and the rest come out exactly
1, √33/6 twice and (5 + √33)/12 twice, with 2(√33/6)² − 1 = 5/6 the half-angle
identity and (5 + √33)/12 = cos 60° cos θ + sin 60° sin θ.

So the same angle runs through the whole construction: it is the rotation the
spindle uses, the radius its targets sit on, and the offset that spaces the
hexagons whose orientation bits carry the forcing.

Two structural facts constrain any redesign. Auxiliaries are **Minkowski sums** —
the point one away from circle points u and v is the pivot reflected across the
chord, which is just u + v — so the auxiliary set is H₁ + H₂ + …, and two of them
are one apart exactly when |Δu + Δv| = 1, an equation with a *discrete* solution
set in the hexagons' relative angle. Scanning that angle finds nothing, because
the good values are measure zero; solving it gives ten per pair, and the
half-angles only appear once there are three hexagons, since they come from
edges *between* different hexagon pairs. And the always-confined points — those
whose two circle neighbours are adjacent — are exactly the ones at √3 from the
pivot, where the chord-1 angle is 2 arcsin(1/(2√3)) = θ, which does not divide
360°, so their graph is a union of paths: **bipartite, never even an odd cycle.**
Orientation-dependence is forced, not a quirk.

**So the lift is an exact and standard question, and it is about choosability
rather than chromatic number:** at five colours the auxiliary graph must fail to
be list-colourable with lists of sizes 3 and 4. A 4-chromatic subgraph all of
whose vertices carry the *same* list of three is one sufficient way — which is
why the Moser spindle and the 19-vertex jointly forced construction above are the
pieces to try — but it is not the only way, and the non-uniform lists are where
de Grey's construction gets its extra reach.

Searched over that family: hexagons chosen from de Grey's own offsets, all
Minkowski-sum auxiliaries, every orientation. Three hexagons at 0, θ/2, θ
refuse **8 of 8** orientations at four colours — that is the 127-vertex gadget
above. At five colours, with up to five hexagons and 360 auxiliaries, **0 of 32**
orientations refuse. The lists of size 3 and 4 are simply too generous for a
depth-one design.

The scope of that negative is worth stating exactly: it covers auxiliaries
adjacent to two circle points and nothing deeper.

**The second level was built, and it does not help.** Every point one away from
two circle points is a Minkowski sum u + v, so the depth-one design is already
exhausted — no further confined point exists without enlarging the circle. Points
attached to *auxiliaries* instead have no list at all, only propagation, so only
a solver sees them: adding all 498 of them to the gadget, 625 vertices and 3324
edges, leaves the pressure at 2.

### What a core of three actually needs, and why the gadget cannot host one

Pressure 3 was never the target — the theorems pin the core size at **exactly
three**, and pressure 2 is the condition that makes three right, not an obstacle.
But the gadget is **4-colourable**, so at five colours the pivot can always take
a fifth colour nobody else has and no core exists at all, of any size. That is
the criticality corollary again, from the other side: **a core at k = 5 needs a
host that is 5-chromatic with the pivot non-critical.** The gadget supplies
pressure; it cannot supply that.

And one honest measurement about how loose the pressure bound is. The gadget is
4-chromatic — not 3-colourable — with pressure 3 at four colours, which *permits*
a core of one. Its smallest core over all 127 pivots is **seven**. Necessary is a
long way from sufficient.

### The wall, stated precisely

Two halves that have never been in the same graph:

| | pressure | can host a core at k = 5 |
|---|---|---|
| three-hexagon gadget | 3 at k = 4, 2 at k = 5 | **no** — it is 4-colourable, so the pivot always finds a fifth colour of its own |
| de Grey's G | flat 2 | **no** — measured inert at every pivot; the criticality explanation is retracted, so this is now an observation without a reason |

Grafting was tried both ways and neither cures the other. Landing the gadget's
pivot on G's hub leaves that hub critical, because G is 5-vertex-critical and so
G − hub is 4-colourable, and the gadget minus its pivot is 4-colourable too;
the counterexample builder runs out, as it must. Placing a translated copy of G
so it *avoids* the pivot does make the pivot non-critical in principle, but over
204 placements the two never share more than a vertex or two, and near-disjoint
copies colour independently — their colours can be permuted against each other,
so no fixed target set is ever forced. Adding the whole second level, 625
vertices, leaves the gadget 4-colourable still.

So the requirement is sharp and unmet: **a 5-chromatic host, with the pivot
non-critical, substantially overlapping a pressure gadget.** Each piece exists
separately. Nothing here puts them in one graph.

### The obvious resolution, and why it is dead

There is a real tension. Rigid graphs have few colourings and so small cores —
but the most rigid are the vertex-critical ones, and criticality kills cores
outright. Loose graphs escape criticality, but their cores are huge: on
`G ∪ f(G)` a counterexample can park the free colour anywhere, and hundreds of
rounds of counterexample-killing close nothing.

The obvious way out is to add **one** point to a k-critical graph. In W = G + v
every old vertex u still has W − u ⊇ G − u, which is (k−1)-colourable, so u
stays critical; only v has W − v = G. So v is the unique non-critical vertex,
the unique possible pivot, and G keeps all its rigidity.

**It is provably useless.**

> **Theorem.** Let G be k-vertex-critical and W = G + v. Then every core of v
> contains all of V(G) ∖ N(v) — so the minimal core is the whole graph but for
> the pivot's neighbours.
>
> *Proof.* Fix u ∉ N(v). G − u is (k−1)-colourable, and v's neighbours all lie
> in it, so W − u is too; colour it with 1…k−1 and give u the colour k. Then u
> is the *only* vertex carrying k and none of v's neighbours does, so recolouring
> v to k stays proper. In that colouring c(v) = k = c(u) and nothing else has
> it, so any target set avoiding u misses c(v). ∎

Verified on the Moser spindle, which is 4-critical: adding any exact point one
away from two of its vertices gives a pivot of degree 2 whose minimal core is
**exactly** the five vertices outside its neighbourhood, every one forced in.

So a usable core needs a **third** condition on top of the other two: no vertex
may be leavable alone in a colour. Nothing here satisfies all three.

### What the three conditions really ask for

They have a classical name between them. What makes a core hard to shrink is
that colour *classes* move: T has to meet every class that could be free at the
pivot, and in a loose graph the classes are large and mobile. **Pin the classes
and T shrinks to one representative each.**

> In a **uniquely k-colourable** graph — one whose k-colouring is unique up to
> permuting colours — a pivot of pressure q has a core of exactly **k − q**.

At five colours with the pressure 2 that every graph here measures, that is a
core of exactly **three**, which is precisely the size the blocking bounds
allow. So the remaining object has a name:

> **A uniquely 5-colourable unit-distance graph**, with a pivot whose three
> free-class representatives sit at radii and angles matching one of the 27 344
> blocking patterns, gives **χ(ℝ²) ≥ 6**.

The mechanism is visible one level down, and it recovers the oldest fact in the
subject. The triangular lattice **is** uniquely 3-colourable — its colouring is
the Eisenstein residue modulo (1 − ω) — and measuring a pivot there gives
pressure 2 and a core of size **one**, at squared distance 3. That is the
classical rhombus: √3 forces two points to agree at three colours *precisely
because the lattice's colour classes cannot move*.

It also closes the loop with criticality. A graph is uniquely k-colourable
exactly when the forced-same relation has k classes, and a k-vertex-critical
graph has no forced-same pair at all. **The two theorems are the two ends of one
axis**, and the object wanted sits at the far end from de Grey's G.

### Why the frontier is exactly at five

Two facts already proved combine into a ladder, with no search in it. A unit
circle is bipartite, so a neighbourhood containing an edge has pressure **2 for
free** and nothing more without ambient help. The pressure theorem then makes
the smallest possible core `k − 2`, and blocking reaches `r ≤ 3` and no further.

| k | free core | blocked by |
|---|---|---|
| 3 | **1** | the classical spindle. Rigidity is *free* here, since 2 = k−1 means the circle alone determines the centre's colour — which is exactly why the triangular lattice is uniquely 3-colourable and √3 forces agreement |
| 4 | **2** | counting. de Grey's construction |
| 5 | **3** | misalignment only, and only with reflections — the free pressure **exactly saturates** the blocking bound, with no slack anywhere |
| 6 | **4** | *nothing blocks four.* The method is not hard here, it is impossible |

So five is not the frontier because nobody searched hard enough. It is the last
value of k at which the free pressure of a unit circle and the largest blockable
core still meet — and they meet exactly.

### The distance to the target, in one number

> **Theorem.** A uniquely k-colourable graph has pressure **exactly k − 1 at every
> vertex.** Pressure is at most k − 1 always, since a vertex's own colour never
> appears in its neighbourhood; and if one had two free colours, switching between
> them would move it to a different class and give a genuinely different partition,
> not a permutation. ∎

That turns "how close is this graph to the target" into a per-vertex measurement
with a gradient — `unique_colouring_defect` reports `k − 1 − pressure(v)` — and
it is monotone in added points, so a search can climb it.

- **k = 3**: pressure 2 is exactly the free pressure of a unit circle, so unique
  3-colourability costs nothing. Measured on a triangular-lattice patch: defect
  **zero at all 37 vertices**.
- **k = 4**: pressure 3 is one above free. Sa reaches it at some vertices — that
  is where its forcing comes from.
- **k = 5**: pressure 4 is two above free, and nothing measured here reaches even
  3. Every graph tried comes back at a flat 2.

**The gap is 2 against 4**, in the same units as everything else in this file.

### One invariant, and the whole problem in one table

Strip the pivot out of the core condition and a single graph invariant is left:

> **ρ(W, k)** = the least size of a set that uses all k colours in **every**
> k-colouring — a rainbow-forcing set.

Every bound above is a statement about it. In a k-vertex-critical graph **ρ = n**
(colour W − u with k−1 and give u the kth; a set omitting u misses that colour,
so every vertex is needed — that *is* the inertness of de Grey's G). In a
uniquely k-colourable graph **ρ = k**, one representative per class.

And it converts straight into cores, with the pivot doing the work:

> **Theorem.** If S is rainbow-forcing and p is any point, **S ∖ N(p) is a core
> of p** — because N(p) together with it contains S. So the core has size
> `|S| − |S ∩ N(p)|`, and all that is needed is a pivot adjacent to `|S| − 3`
> elements of S.

|S| = 4 needs one such element, placed trivially; |S| = 5 needs two, which any
pair less than 2 apart supplies through its circle intersections; |S| = 6 needs
three concyclic at radius **exactly one**, and then p is their circumcentre. (One
trap, met on the first attempt: p must not lie in S. A minimal forcing set loses
the property when any element is dropped, so a circumcentre that happens to be a
forcing vertex removes its own target — measured on Sa as a perfectly good
circumcentre of degree 30 whose core was not one.)

Measured:

| graph | n | k | ρ |
|---|---:|---:|---:|
| triangular-lattice patch | 37 | 3 | **3** — equals k, as unique colourability requires |
| de Grey's Sa | 397 | 4 | **6** |
| de Grey's Y | 791 | 4 | **9** |
| de Grey's G | 1581 | 5 | **1581** — critical, so every vertex is needed |
| G ∪ (G+t), best overlap | 2938 | 5 | **> 400** |

**That is the whole gap in one number.** At three and four colours the forcing
sets are tiny, so cores of the blockable size are within reach of a well-placed
pivot. At five they explode past 400, and a core of three is not a matter of
searching harder — it is 400 away.

### And stacking copies can never close it

A forcing set meets every colour class of every colouring — equivalently, every
independent set I with `W − I` still (k−1)-colourable. That reading kills the
whole family of constructions this package kept returning to.

> **Theorem.** Let W split as A, B and a shared part, with `W − a − b`
> (k−1)-colourable for every non-adjacent a ∈ A, b ∈ B. Then every forcing set
> contains **all of A or all of B**, so **ρ ≥ min(|A|, |B|)**.
>
> *Proof.* For such a pair, colour W − a − b with k−1 and give a and b the kth;
> they are non-adjacent, so it is proper, and {a, b} is then a colour class. A
> forcing set must contain a or b. Over all pairs it is a vertex cover of the
> complete bipartite graph between A and B — and the only vertex covers of that
> are A and B. ∎

The hypothesis is exactly what a union of two k-critical graphs supplies:
deleting one vertex from each copy leaves both (k−1)-colourable. Verified on two
Moser spindles glued at two vertices — **all 22** non-adjacent cross pairs are
killable, and the forcing set comes back as one whole side plus both shared
vertices, ρ = 7 against the bound's 5.

For `G ∪ (G+t)`, |A| = |B| = **1357**. So ρ ≥ 1357 there, and the measured
"> 400" was not the loop running out of patience. **No stack of copies of a
critical graph can ever have a small forcing set, hence never a small core,
hence never a blockable one.** Every union in this package was dead before it
was built.

And it gets *worse* with more copies. With three pairwise-overlapping copies a
forcing set must hit every cross **triple**, so it is a vertex cover of a
complete tripartite 3-uniform hypergraph and has to swallow **two** whole parts.

### When ρ is n, and therefore when it can be small

Two disjoint reasons force ρ = n, and between them they cover everything here at
five colours.

- **k > χ(W).** Every vertex is then removable: χ(W − u) ≤ χ(W) ≤ k−1, so u can
  be left alone in the kth colour and every forcing set needs it.
- **W is k-vertex-critical.** Same conclusion, same colouring.

So ρ can only be small where **χ(W) = k exactly and W is not vertex-critical**.
Measured:

| graph | k | ρ | critical (sampled) |
|---|---:|---:|---:|
| three-hexagon gadget | 4 | **9** | **0 / 12** |
| three-hexagon gadget | 5 | > 123 | 12 / 12 |
| 19-vertex joint core | 4 | 19 = n | 12 / 12 |

The gadget has both properties at four colours and is useless at five for a
reason that has nothing to do with its geometry — it is 4-chromatic. G is
critical. The unions fall to the cross-pair theorem. **Nothing has both at
five.**

Which returns the same object from the other side: few realisable colour classes
is what makes ρ small, and a graph with exactly one 5-colouring up to permutation
has exactly five of them, giving ρ = 5. The target is a **uniquely 5-colourable
unit-distance graph** — which by the pressure theorem needs pressure 4, every
neighbourhood using four colours, at *every* vertex.

## Why the rigidity was never there: coset colourings

Let M be the ℤ-module generated by a graph's **edge vectors**. A group
homomorphism

> φ : M → ℤ/n with φ(d) ≠ 0 for every edge vector d

*is* a proper n-colouring — c(p) = φ(p), and adjacent points differ by an edge
vector. It is constant on cosets of ker φ, so it is as regular as a colouring
gets: the exact opposite of rigidity, since it composes with the automorphisms
of ℤ/n and with any translation of the module, so colour classes move freely.

Searched by SAT over the coordinates, so dimension is no obstacle, and verified
directly rather than on the solver's word:

| graph | dim | edge vectors | ℤ/5 |
|---|---:|---:|---|
| three-hexagon gadget | 8 | 18 | **exists** |
| 19-vertex joint core | 16 | 27 | **exists** |
| de Grey's G | 32 | 133 | **exists** |

**Every graph in this package is 5-colourable by cosets.** That is why every
pressure measurement came back at a flat 2, why no forced-same pair ever
appeared in 8549 queries, and why the forcing sets are enormous — it was one
fact, not five coincidences.

It also gives a **screen** that costs seconds: a graph whose edge-vector module
admits a ℤ/5 homomorphism can never be 6-chromatic, whatever its size.

And it names the design target sharply. φ must avoid every edge vector, so
writing D for their images in M/5M, a φ exists unless the hyperplanes d^⊥ cover
the whole dual — which needs D to meet every hyperplane, a **blocking set**. The
smallest is a projective line, **q + 1 = six points**. So: *six unit vectors
whose reductions mod 5 represent the six points of a projective line* rule out
every coset colouring at once.

### Where a coset colouring can and cannot be blocked

> **Theorem (rank 2 never blocks).** If the edge vectors span only rank 2 mod 5
> then M is a plane lattice, every unit vector has the same norm N, and the
> value of the quadratic form on a projective point is well defined up to
> squares — so all of them land in **one square class, three of the six points**
> of the projective line. Three hyperplanes cover 13 of the 25 points of
> (ℤ/5)², so a φ always survives.

Measured on the Eisenstein lattice at norms 1, 3, 7, 13, 21, 49 and 91: every
one gives exactly **three** classes, and which three is decided by whether N is a
square mod 5 — {(0,1),(1,0),(1,1)} when it is, {(1,2),(1,3),(1,4)} when it is
not. Even **24** unit vectors, at norm 91, give three.

**Rank 3 fails too**: the unit vectors lie on a conic of PG(2,5), and a conic has
10 exterior lines. From **rank 4** upward Chevalley–Warning makes every hyperplane
carry vectors of the right norm, so blocking becomes possible in principle.

**And counting is not enough.** A random φ survives m hyperplanes with
probability (4/5)^m, so coverage needs roughly `m > 7.2 r`. That predicts the
gadget (r = 4, m = 18, threshold 29) correctly and de Grey's G (r = 16, m = 133,
threshold 115) **wrongly** — G clears the count and still admits a φ. Being many
points is not the same as being the right points on the quadric. Every
root-of-unity step set up to n = 105 admits one too: ℤ[ζ_n] has n directions
against rank φ(n), a ratio never above about 3.5.

### And the cheapest blocking set is unreachable

Blocking asks the directions to meet every hyperplane — a blocking set — and in
PG(r−1,5) the smallest is a projective **line**, six points. So the cheapest
route is six unit vectors whose directions are the six points of a line.

> **Theorem.** No projective line over F₅ has all six of its points carrying a
> quadratic form value in one square class. Hence the directions of unit
> vectors — all satisfying Q(d) = N for a single N — never contain a complete
> line.

Checked exhaustively over every binary form (a,b,c) over F₅ and every target N:
the maximum is **five**, reached only when the form degenerates to rank one. By
hand: anisotropic gives 3 of 6 (the square classes split the line evenly);
hyperbolic gives 2 (two points are isotropic, carrying Q = 0); rank one gives 5,
the sixth point being the radical.

Measured across pairs of imaginary quadratic fields — the only source here of
infinitely many unit vectors at *fixed* rank, since the modulus-one elements of
ℚ(√−d₁, √−d₂) are exactly the products of one from each factor, generated by
things like (3+√−7)/4 and the Moser rotation (5+√−11)/6 — the direction sets
reach **25 at rank 4** and contain **zero** complete lines, on every pair tried.

One trap, which produced a false positive before it was found: some generators
have denominators divisible by 5, such as (1+3√−11)/10. The module then stops
being 5-integral, clearing denominators makes *every* vector divisible by 5, and
the search reports "no homomorphism" for reasons of arithmetic bookkeeping and
nothing else. Generators must be filtered to denominators coprime to 5.

### Where a blocking set finally exists

The multiquadratic families fail quantitatively and finally. The projective
direction count of the modulus-one group mod 5 is a **product of small factors**
— 3 where 5 is inert in a quadratic factor, 2 where it splits — so
ℚ(√−d₁,…,√−d_t) of degree 2t gives at most **3^t** directions against
PG(2t−1,5)'s (5^2t−1)/4 points. Measured: 6 at (7,11), 9 at (7,23), **27** at
(7,23,43) against **97 656**. The ratio (3/25)^t collapses, and more generators
do not help — the group is finite and already exhausted.

The cause is the splitting: in a multiquadratic field the Galois group is (ℤ/2)^t
and the decomposition group at 5 is cyclic, so the residue degree is at most 2
and 𝒪/5 breaks into tiny fields. A *large* norm-one group needs the decomposition
group to be everything — a **cyclic** Galois group with 5 **inert**, i.e. ℚ(ζ_n)
with 5 a primitive root mod n.

**n = 7 qualifies**: 5 has order 6 in (ℤ/7)^×. Then 𝒪/5 = F₅⁶ and the norm-one
subgroup has (5⁶−1)/(5³−1) = **126** elements. Modulus-one elements come free
from Hilbert 90 — u = α/conj(α) has modulus one for every α, with denominator a
norm that only has to stay coprime to 5.

> **63 of those directions, at full rank 6, admit NO homomorphism to ℤ/5.**
> Verified by brute force over all 5⁶ = 15 625 maps rather than on the solver's
> word: **zero survive.**

It is the first step set here with no coset 5-colouring at all. What that is and
is not: it removes the structural colouring that every other graph in this
package had; it does **not** make any particular graph 6-chromatic, since an
unstructured 5-colouring may still exist and only a solver can say. It is a
necessary condition, met for the first time.

Two caveats, stated because they bound what the tool proves. The search embeds M
in ℤ^d by clearing a common denominator, so every φ it **finds** is genuine
(restriction is a homomorphism) while a "none found" is only a statement about
that embedding — it screens *in*, not *out*. And that clearing multiplies every
vector by one integer, which made the whole set look divisible by 4 and 6 until
the common content was divided out; the divisibility obstructions at n = 3, 4, 6
are real only after that correction.

### Where blocking begins: the prime 29

Grouping the modulus-one elements of ℚ(ζ₇) by denominator locates the
obstruction exactly. Taking all of them up to each bound:

| denominator ≤ | 1 | 2 | 4 | 8 | 11 | 16 | **29** |
|---|--:|--:|--:|--:|--:|--:|--:|
| directions | 7 | 21 | 31 | 33 | 35 | 37 | **87** |
| blocks ℤ/5 | no | no | no | no | no | no | **yes** |

Nothing under 29 ever blocks, however many elements are collected — and
**29 = 4·7 + 1 is the least rational prime splitting completely in ℚ(ζ₇)**.
Splitting is what supplies many independent modulus-one elements sharing one
small denominator, which is exactly what covering PG(5,5) needs. The
denominators appearing next — 43, 71, 113, 127 — are the following primes
≡ 1 mod 7, as that reasoning predicts.

Blocking is a covering problem, so it has an exact optimum, and
`minimum_blocking_set` computes it by MaxSAT rather than greedily — greedy
carries a ln(points) factor and reported 25 directions where the structure
allows far fewer. It recovers the projective line of six at rank 2, and
correctly reports that the triangular lattice's three directions cover nothing.

### The first blocked graph, and why it is only 3-chromatic

Every modulus-one element of denominator ≤ 29 as a step, two rounds:
**15 313 vertices, 30 276 edges**, realising all 87 directions.

```
87 edge vectors; coset 5-colouring: NONE -- blocked
3-colourable: True
```

The first half is a first for this package — the structural colouring that
every other construction here admitted is gone. The second half is a theorem,
not bad luck.

> **Theorem.** A unit-distance graph over a field K contains a triangle **iff**
> ζ₆ ∈ K.

Three mutually unit-apart points are equilateral, so one is another rotated 60°
about the third: multiplication by a primitive sixth root of unity, which must
therefore lie in K. Conversely ζ₆ builds one outright. The roots of unity of
ℚ(ζ₇) are exactly **μ₁₄**, and 6 ∤ 14, so **no graph over ℚ(ζ₇) has a single
triangle however large it grows.** Clique number 2, measured average degree
3.95 — and every high-chromatic unit-distance graph known leans on triangles
throughout.

### Blocking and folding do not trade off

A first reading of the accompanying table suggests they do:

| graph | n | m | \|S\| | rank | corank | χ | blocked |
|---|--:|--:|--:|--:|--:|--:|:--:|
| Moser spindle | 7 | 11 | 7 | 4 | 3 | 4 | no |
| triangular patch | 121 | 320 | 3 | 2 | 1 | 3 | no |
| de Grey S | 39 | 18 | 8 | 4 | 4 | 3 | no |
| de Grey Sa | 397 | 1974 | 15 | 4 | 11 | 4 | no |
| de Grey Y | 791 | 3938 | 33 | 8 | 25 | 4 | no |

Low rank everywhere, high corank, never blocked. But folding needs *relations*
among the steps — ℤ-independent steps build a tree, and a tree is bipartite —
while blocking needs hyperplanes covering the dual, and **both are monotone
increasing in the step set**: another step adds a hyperplane and can only add
relations. They never trade against each other. The known graphs miss blocking
for want of steps, not for want of rank, and the object to build is the
**union** of a folding set and a blocking one.

That names the field between them. Triangles need ζ₆, so 3 | n; blocking needs
a completely split prime, which is where ℚ(ζ₇) came from. The smallest
cyclotomic field with both is

> **ℚ(ζ₂₁) = ℚ(ζ₃, ζ₇), degree φ(21) = 12**

— carrying the whole Eisenstein lattice and its triangles while inheriting
ℚ(ζ₇)'s split primes. In it 5 has order 6 in (ℤ/21)^×, so 5 splits into two
primes of residue degree 6 rather than staying inert. And blocking is
**inherited upward for free**: a φ on the degree-12 module would restrict to a
homomorphism on the ℚ(ζ₇) submodule, nonzero on all 87 directions, and none
exists.

### The wall at five colours is exactly one colour wide

Squeezing the circle into two colours does not hand every auxiliary the same
list. At k = 5, with the circle in colours {0,1}:

- an auxiliary seeing **both** gets the list {2,3,4} — size 3, and *every*
  such auxiliary gets the **same** list, so colouring that group is ordinary
  3-colouring;
- an auxiliary seeing only one gets a list of size 4, which is slack.

So the condition is not on the whole auxiliary graph but on the **confined
set**, and only in the orientations that actually arise:

> The **local** mechanism behind pressure 3 — the one the k = 4 construction
> actually runs on — is the confined set's list problem, in every proper
> 2-colouring of the circle.

Stated that way deliberately. An earlier draft of this section claimed the
condition was *necessary*, and it is not: a 3-colourable confined set does not
by itself give a colouring of the whole graph, and pressure 3 could in
principle come from deeper structure. What follows explains the measurements
and bounds what the local mechanism can do — it is not a proof that the
pressure must be 2.

Two circles meet in at most two points, so no auxiliary ever sees three circle
points: the list sizes are exactly 3 and 4, with nothing in between.

A first guess that the auxiliary graph's chromatic number was the obstruction
is **wrong**: measured on de Grey's Sa at its best pivot, χ(A) = 4 already,
degeneracy 4, and the pressure at five colours is still 2. The lists are what
differ. Measuring the confined set instead, over all 32 orientations (the
circle is five hexagons, each a 6-cycle with two proper 2-colourings):

| χ(confined set) | 2 | 3 | 4 |
|---|--:|--:|--:|
| orientations | 4 | **28** | **0** |

**Maximum 3, needed 4, in all 32.** The wall is exactly one colour wide, and
uniformly so — not a few awkward orientations but every one of them.

### The confined set is indexed by a cut

Write `bits[a]` for the parity chosen on hexagon `a`; the circle point at
position `i` in it takes colour `(i + bits[a]) mod 2`. So the auxiliary
`u_i + v_j` drawn from hexagons `a` and `b` is confined exactly when

```
i + j + bits[a] + bits[b]   is odd.
```

Two consequences, both measured rather than assumed.

**Same hexagon:** the bits cancel, so those auxiliaries are confined in *every*
orientation. They are the points at **√3** from the pivot — and their graph has
maximum degree **one**: a matching, 9 disjoint edges on 18 points. They can
contribute 2 to a chromatic number and never more.

**Across hexagons:** only `eps_ab = bits[a] XOR bits[b]` matters, and `eps` is a
**cut** of `K_t`, so `eps_ab + eps_bc + eps_ac = 0` for every triple. The `2^t`
orientations give only `2^(t−1)` distinct confined sets, and no design can
choose the pair-parities independently — at t = 3 exactly 4 of the 8 patterns
arise, and every missing one breaks the triangle identity.

Measured maxima of χ(confined set) over all orientations:

| | auxiliaries | χ(confined) |
|---|--:|---|
| 2 hexagons | 48 | [1, 1] |
| 3 hexagons | 126 | [2, 3] |
| de Grey Sa, 5 hexagons | 150 | [2, 3] |

Four is what is needed, in every orientation, and nothing here reaches it.

### Why k = 4 works and k = 5 does not, in one number

Adding hexagons in de Grey's own angle family takes the auxiliaries from 126 to
798 and leaves χ(confined) at [2, 3] throughout. That asks for an explanation,
not more search, and the explanation is a single statistic.

**The confined set is 2-degenerate.** Worst orientation at each size:

| hexagons | auxiliaries | confined | max degree | degeneracy |
|--:|--:|--:|--:|--:|
| 3 | 126 | 72 | 4 | **2** |
| 4 | 240 | 132 | 4 | **2** |
| 5 | 390 | 210 | 4 | **2** |
| 6 | 576 | 306 | 4 | **2** |
| 7 | 798 | 420 | 4 | **2** |

The confined set grows nearly sixfold and the degeneracy does not move. And
degeneracy is exactly what the list-colouring argument turns on — peeling
low-degree vertices greedily gives

```
d-degenerate  =>  (d+1)-choosable
```

so a 2-degenerate confined set is **3-choosable**. That settles both colour
counts at once, in opposite directions:

- **k = 4.** Lists of size 2. A 2-degenerate graph need *not* be 2-choosable —
  an odd cycle is 2-degenerate with list chromatic number 3 — so the lists can
  fail, and de Grey's Sa reaches pressure 3.
- **k = 5.** Lists of size 3. Every 2-degenerate graph **is** 3-choosable, so
  the lists always complete and the pressure is 2. No number of hexagons
  changes that, because none of them changes the degeneracy.

> The frontier at five colours is not a search that has not yet succeeded. The
> mechanism the method runs on lives in the gap between *"2-degenerate is not
> always 2-choosable"* and *"2-degenerate is always 3-choosable"*, and at five
> colours it falls on the wrong side by exactly one.

Reaching pressure 3 **through this mechanism** needs a confined set of
**degeneracy ≥ 3** — a statement about the geometry of Minkowski sums of
hexagons, not about how hard the search is run. Reaching it some *other* way is
not excluded by any of this; nothing measured here does.

### How much of the design space that actually covers

Two auxiliaries from the **same** pair of hexagons differ by `D1 + D2`, and

```
|q - q'|^2 = |D1|^2 + |D2|^2 + 2 Re(t z) = 1,    t = r_a conj(r_b)
```

is a **line in t meeting the unit circle** — so for two hexagons the good
angles are a finite set. Enumerating all 31 × 31 pairs of hexagon differences:
48 solutions, **eight** distinct modulo 60°. Measured at each:

| degeneracy | 0 | 1 | 2 | ≥3 |
|---|--:|--:|--:|--:|
| angles | 1 | 2 | 3 | **0** |

One case is free and useless: `D2 = 0` — same `v`, adjacent `u` — holds at
every angle, but confinement of `u_i + v_j` turns on `i + j` and adjacent `i`
differ by one, so **every always-available edge joins a confined auxiliary to
a non-confined one**. That is why Pythagorean rotations (cos and sin both
rational, so the whole thing lives in ℚ(√3)) leave the confined set with no
edges at all — measured, degeneracy 0 across 40 configurations.

**What this does not show.** The enumeration is complete for *two* hexagons
only. With three, an edge can join auxiliaries from **different pairs** — `q`
from (a,b) and `q'` from (a,c) — which is two free angles against one
equation: a **curve**, not a discrete set. de Grey's θ/2 is exactly such a
case, absent from the eight, and χ(confined) is 1 at two hexagons and jumps to
3 at three.

> So the flat degeneracy measured as hexagons are added describes **one curve
> through a continuous space**, not the space. It explains why de Grey's family
> stops where it does. It does not close the route.

### Scanning the surface, not the curve

With three hexagons the confined set's edges come from equations relating
**two** free angles, so the space is a surface. It can still be scanned,
because a configuration is rich exactly where many equations hold at once.
Fixing `α₁`, an edge between `q = u_i + v_j` from pair (0,1) and
`q' = u_i' + w_l` from (0,2) needs

```
|(w^i - w^i') + e^(i a1) w^j - e^(i a2) w^l| = 1
```

which for `A` = the first two terms and `C = A conj(w^l)` reads
`Re(C e^(-i a2)) = |A|²/2`, so `a2 = arg C ∓ arccos(|A|/2)` whenever `|A| ≤ 2`.
Each `(i, i', j, l)` gives up to two values, 2160 in all, and the rich
configurations are the **histogram peaks**.

The method reproduces de Grey's own configuration as a check: at `α₁ = θ/2`
the value `α₂ = θ` carries multiplicity 144, and the configuration measures
126 auxiliaries, 306 edges, confined degeneracy 2 — agreeing exactly with the
field arithmetic.

**Scanned over 900 values of α₁ and the six richest α₂ at each — 5400
configurations — nothing exceeds degeneracy 2.**

Two measurement bugs are worth recording, because both made the scan *blind*
rather than wrong-looking: rounding auxiliary coordinates to 1e-6 while testing
distances against 1e-7 found 50 of de Grey's 306 edges (keys are now rounded
to 1e-9, where the arithmetic really carries 1e-15); and the largest histogram
peak is always `α₂ = α₁`, the same six points, so coincident offsets are
dropped before ranking rather than after.

### What the confined set looks like

On de Grey's own three-hexagon configuration every confined auxiliary has
degree **0, 2 or 4 — never odd**, with 42 of 72 isolated, 36 edges, and
components of cycle rank 1 or 4.

That looked like a law. It is not: over 1200 configurations sampled across the
three-hexagon surface, **1276 orientations carry an odd confined degree** and
degree 5 occurs. The even degrees come from the reflective symmetry of that
particular offset family, not from the construction.

What does hold, across 1200 configurations and 9600 orientations:

| largest confined degree | largest **degeneracy** | needed |
|--:|--:|--:|
| 5 | **2** | 3 |

Never 3 — which is what lists of size 3 would need to fail.

The peak method extends a hexagon at a time: given the offsets already placed,
an edge joining an auxiliary that uses the **new** hexagon to one that does not
reads `|r_new w^m − X| = 1` with `X` the old auxiliary minus the circle point
it pairs with — the same line-meets-circle problem. Over three free angles, 360
four-hexagon configurations: **still 2.**

So the cap holds over a *complete* enumeration at two hexagons, 9600
orientations at three, 360 configurations at four, and de Grey's own family out
to seven. Stated as a measurement, not a theorem: the surface is continuous and
only its histogram peaks were evaluated.

### And the obvious generalisation is vacuous

The confined set is one subgraph. The honest object is everything outside the
circle, where the squeeze gives `L(v) = k − |colours v sees|` — 3, 4 or 5 at
k = 5 — and greedy completes the list colouring unless some subgraph has
`deg(v) ≥ L(v)` throughout. That maximal surviving subgraph, the **L-core**,
would be the exact greedy obstruction. Smallest core over every orientation:

| | Sa (397) | Sb (397) | Y (791) | gadget (127) |
|---|--:|--:|--:|--:|
| k = 4 | 366 | 366 | 730 | 108 |
| k = 5 | 360 | 360 | 718 | 108 |

**Non-empty everywhere and at both colour counts** — these graphs have average
degree around ten and almost nothing peels. So the greedy criterion separates
nothing: it does not explain why the pressure is 3 at four colours and 2 at
five, and it yields no new sufficient condition.

That is why the degeneracy result above is stated about the confined set's
*mechanism* and not about the pressure. The mechanism is genuinely sufficient
when it fails — an odd cycle on one shared 2-list is infeasible outright, which
is what k = 4 runs on — and at five colours it never fails. Whether pressure 3
could come from somewhere else stays open.

### Degree efficiency: what blocking actually costs

Blocking and folding are both monotone in the step set, so they do not trade
off directly. **Density per vertex does**, and one statistic shows it:

```
efficiency = average degree / unit vectors available in the module
```

A rank-2 module is discrete, so a patch of it is **closed** — nearly every
point has all its neighbours present. A module of rank ≥ 3 is dense in the
plane, so no bounded region contains a closed piece, every ball is boundary,
and most available steps land outside it.

| graph | n | m | steps | avg degree | efficiency | blocked |
|---|--:|--:|--:|--:|--:|:--:|
| triangular patch | 121 | 320 | 6 | 5.29 | **88.2%** | no |
| de Grey S | 39 | 18 | 16 | 0.92 | 5.8% | no |
| de Grey Sa | 397 | 1974 | 30 | 9.94 | 33.1% | no |
| de Grey Y | 791 | 3938 | 66 | 9.96 | 15.1% | no |
| de Grey G | 1581 | 7877 | 134 | 9.96 | 7.4% | no |
| ℚ(ζ₇) ball | 15 313 | 30 276 | 174 | 3.95 | **2.3%** | **YES** |
| ℚ(ζ₂₁) ball | 16 015 | 32 722 | 178 | 4.09 | **2.3%** | **YES** |

Efficiency falls monotonically as the structures get richer, and blocking
appears only at the bottom. Note what does *not* fall: de Grey's three sizes
all sit at average degree **9.96**, unchanged. What collapses is the fraction
of the available density a finite construction manages to collect.

> The cost of blocking is not fewer neighbours. It is needing forty times as
> many steps to get the same ten.

### A blocked graph cannot be a lattice

Adding steps never hurts blocking or folding, but it does **dilute a ball**: at
radius 2 over 178 steps only about one step-application in ninety lands back
inside, which is why the blocked graphs here come out with average degree near
4. Density wants **few, highly related** steps — a lattice, where every
translate lands on a point. And there the obstruction is absolute.

> **Theorem.** A unit-distance graph whose edge vectors generate a *discrete*
> subgroup of ℝ² can never block.

A discrete subgroup of ℝ² is ℤ^r with r ≤ 2, so the dual is PG(1,5): six
points whose hyperplanes are single points, so covering needs **six**
directions. The unit circle meets a plane lattice in at most six points — the
hexagonal case — giving at most **three**. Three against six, never. The bound
is tight in the wrong direction: the triangular lattice attains three, and is
exactly the classical coset 3-colouring.

So a blocked graph must live in a module **dense** in the plane, where "every
point of a region" is not a finite construction and a ball's boundary
dominates its interior. Measured, in ℚ(ζ₂₁) with 6 Eisenstein steps and 174
blocking ones: 16 015 vertices, 32 722 edges, **1056 triangles**, blocked —
and 3-chromatic. Both halves achieved at once for the first time, and still
far from rigid.

### Blocking needs the whole module

The cheapest cover — a pencil of six hyperplanes — needs its six directions to
lie in one 2-dimensional subspace, where they would have to hit all six points
of a PG(1,5) while sharing one norm. No square class allows that, so a blocking
set of unit vectors is **never minimal**, and the question becomes how much rank
it takes.

Constructed rather than sampled (random subsets of ℚ(ζ₇)'s steps have full rank
almost always): span a submodule, then collect every unit step inside it — the
whole unit circle of that submodule, which is what a graph built there would
have.

| rank | submodules with ≥6 unit steps | richest | blocks |
|--:|--:|--:|:--:|
| 3 | 2 | 12 directions | no |
| 4 | 34 | 4 directions | no |
| 5 | 159 | 5 directions | no |
| 6 | the whole module | **87 directions** | **yes** |

Proper submodules simply do not hold enough unit vectors — six to fourteen,
where covering needs far more. **So blocking requires the full rank**, and the
full rank is exactly what makes the module densest in the plane and a ball's
interior vanish against its boundary.

> That closes the loop with the efficiency table: blocking costs 2.3% not by
> accident, but because nothing short of the whole module blocks at all.

### The caveat that bounds all of it

Blocking is necessary and very far from sufficient, and it is worth being
blunt about how far. Attach a **pendant** edge in a blocking direction — one
new vertex of degree one — and that direction joins the edge module and helps
cover the dual, while the chromatic number changes by nothing at all: a
degree-one vertex extends any colouring of the rest greedily. **Any graph
whatever can be made blocked without becoming one colour harder.**

What blocking buys is therefore not a bound but a *measurement that means
something*. While a coset colouring exists the colour classes slide freely and
every rigidity statistic reads flat — which is exactly what happened to every
forcing search here. Removing it is a precondition for the forcing machinery
to have anything to detect. The chromatic number still has to be established
by a solver, on a graph that is blocked **and** rigid, and only the second half
is hard.

### What pressure 3 actually needs

de Grey's Sa reaches **pressure 3 at four colours** — k−1, the classical spindle
regime — with cores down to 7. And it does so with **no forced pair anywhere**:
the forced-different graph on a pivot's circle is exactly its 30 unit-distance
edges, every degree 2, no odd cycle, no forced non-edge at all. The ambient graph
kills every 2-colouring of the circle *jointly*, without pinning any single pair.

That removes the object this package kept failing to find. Pressure 3 at five
colours needs no rainbow and no forced non-edge — it needs ambient rigidity, and
pressure measures exactly that, and never decreases when points are added. What
it has not yielded to is stacking: translated copies at the most frequent
difference vector (|d|² = 1/3, folding 224 vertices), a 60-degree rotation about
a centre folding 789 of 1581, and de Grey's own dihedral group applied to G — all
still flat 2, up to 5533 vertices.


## The missing object, stated precisely

Reading the theorems together narrows the gap more than any one of them does.

The pressure theorem says a core of size `r` at `p` needs `pressure(p) ≥ k − r`.
At five colours a core of **three** therefore needs pressure ≥ 2 — and the
measured pressure is exactly 2, everywhere, on every graph here.

> **Pressure does not exclude a core of three.** It never did. The flat 2 was
> read as a wall when it is only a floor, and the floor is exactly met.

But *exactly met* is the worst place to be, and it would be easy to read that
as more room than it gives. Every colouring must use all k colours on
`N(p) ∪ T`, and the circle supplies at least `pressure(p)` of them — so in the
colourings that squeeze the circle to its minimum, `T` must supply
`k − pressure(p)` colours, **all new**. At k = 5 with pressure 2 and r = 3 that
means three targets carrying three distinct colours, none of them the circle's
two, in every such colouring. Three vertices forced to be rainbow *and*
colour-disjoint from the circle is close to the original problem restated.

Room appears only where pressure **exceeds** k − r, and that is exactly what
four colours has: Sa's pressure 3 against a requirement of far less, which is
why its cores go down to 7 and ρ comes out at 7 on 397 vertices. The spindle
method has always run on that slack.

Blocking a core of three is solved: 27 344 misalignment configurations do it,
and the counting bound (`r ≤ 2`) together with the pressure floor (`r ≥ 3`)
pins the size at exactly three from both sides.

So neither pressure nor blocking is what is missing. What is missing is:

> A 5-chromatic graph `W` with a pivot `p` that is **not essential** —
> `χ(W − p)` still 5, so the criticality corollary cannot give `p` a colour of
> its own — carrying an actual **core of three**: `min |c(N(p) ∪ T)| = 5` for
> some `|T| = 3`.

The first half is easy and known: `W = G ∪ (G + t)` works, because removing any
vertex leaves a whole 5-chromatic copy. The second half has never been found on
anything tested here. **That single measurement is the gap.**

Note what it is *not*. Not a bigger search over de Grey's G, which the
criticality corollary settles in one line. Not more pressure, which is already
at the required floor. Not a better blocking configuration, of which there are
27 344. **One core, of three, at five colours.**

### And all of it is one number after all

A core of size `r` at `p` means `min |c(N(p) ∪ T)| = k`: every colouring uses
all `k` colours on that set. That is exactly what **ρ**, the rainbow-forcing
number, measures — the least size of a set using all `k` colours in every
colouring. So a core of size `r` at `p` forces

```
rho <= deg(p) + r
```

On de Grey's G, whose maximum degree is 60, a core of three needs **ρ ≤ 63**.
Its actual value there is now **open**: the reading ρ = n rested on G being
vertex-critical, which is retracted above. What is measured is ρ ≤ 1580, and
that 1201 vertices are not forcing. The cross-pair bound still holds in form
but needs a critical graph to apply to, which G is not.

So the folded union is no longer excluded in advance. It was simply checked,
and came back empty:
its exact 60° rotation centre folds **789 of 1581**, giving 2373 vertices and
11 832 edges, and the forward core construction finds **no core in 60 steps at
any of four pivots**, with pressure 2 throughout. Confirmation, not discovery.

> So the ladder, the pressure, the cores, the criticality corollary and the
> cross-pair bound are all the same statement about ρ, and the target is:
>
> **a 5-chromatic unit-distance graph with ρ ≤ 63.**

For comparison ρ = k exactly when the graph is uniquely k-colourable. So what
is wanted is a unit-distance graph that is *nearly uniquely 5-colourable* — and
every graph measured in this package has ρ = n or ρ ≥ n/2. That is the whole
distance to the goal, in one number.

### The frontier in one measurement

The ρ reading is only worth anything if it comes out right where the
construction actually succeeds. At four colours de Grey's Sa reaches pressure 3
with cores down to 7 at a pivot of degree 30, which **predicts ρ(Sa, 4) ≤ 37**.
Measured on the same 397 points, one colour apart:

| | ρ |
|---|---|
| Moser spindle, k = 4 | **7** = n (4-vertex-critical, so ρ = n) |
| de Grey Sa, k = 4 | **7** — on 397 vertices |
| de Grey Sa, k = 5 | the same construction runs past **358** without closing |

Seven vertices out of 397 use all four colours in every colouring. That is the
rigidity the whole spindle method runs on, and the prediction is met with room
to spare. **Add one colour to the same graph and the construction that closed
at seven does not close at 358.**

Stated carefully: the 358 bounds the *greedy path*, not ρ itself, since a
different set of that size might still be forcing. What it shows is that the
counterexample construction — the same one, on the same points — is in
completely different regimes at four and five colours.

> That is the frontier, in one measurement, on one graph.

### Small ρ does not need a small critical subgraph

One direction is immediate: a k-chromatic subgraph uses all k colours in every
k-colouring of the whole graph, so

```
rho(G, k) <= |H|   for every k-chromatic subgraph H of G.
```

At four colours that would explain everything — Sa contains Moser spindles,
seven vertices, 4-critical — and it is the obvious reading of ρ(Sa, 4) = 7.

**It is the wrong reading.** The seven vertices the construction returns are
`S = [0, 3, 4, 6, 7, 8, 9]`, which induce **five edges**, have chromatic number
**3**, and include **three isolated vertices**. Not a spindle, not critical, not
4-chromatic. Re-derived from a CNF built from scratch rather than through the
same code: for each of the four colours, no proper 4-colouring of Sa leaves
that colour off S. And minimal — all seven single deletions break it.

> So the forcing is **ambient**. It is carried by the other 390 vertices, not
> by anything inside the set, and the converse of the theorem is false.

That matters for what is left. A core of three at a degree-60 pivot needs
ρ ≤ 63. Had small ρ required a small k-chromatic subgraph, this would be asking
for a 5-chromatic unit-distance graph on 63 vertices, against a published record
of around five hundred — hopeless. **It does not.** It asks for ambient rigidity
of exactly the kind Sa already exhibits at four colours, with a set that is
nearly edgeless.

### One pivot cannot reach five, and nor can seventy-six per cent of the graph

ρ(Sa, 4) = 7 has a mechanism behind it: the pressure at the pivot is 3, so
N(p) always carries three colours, and `p` together with a small piece of its
circle already forces all four. **One pivot suffices at four colours.**

At five it cannot. Pressure is 2 everywhere, so `{p} ∪ N(p)` forces three
colours at most — the pivot's own plus the circle's two — and three is not
five. Measured on de Grey's G, where each test is a single SAT call returning
in under two seconds:

| set | vertices | forcing |
|---|--:|:--:|
| one hub's closed neighbourhood | 61 | no |
| adjacent hub pairs | 38 | no |
| the 133 highest-degree closed neighbourhoods, united | **1201** | **no** |

Seventy-six per cent of the graph, and a 5-colouring still exists leaving one
colour off all of it — against **seven vertices out of 397** at four colours.

**What that proves, and what it does not.** A superset of a forcing set is
forcing, so a non-forcing set contains *no* 5-chromatic subgraph: any
5-chromatic subgraph of G must use a vertex outside those 1201. It does *not*
bound ρ itself, since some other set of that size might force.

It also bears on the criticality question from an unexpected side. If G had a
small 5-chromatic subgraph it would sit in the dense part, and this says it
does not — consistent with G being vertex-critical after all, and with the
published smaller 5-chromatic graphs being separate constructions rather than
subgraphs of this one.

### ρ only goes down when structure is added

If G sits inside W, every proper k-colouring of W restricts to one of G, so a
set forcing in G forces in W:

```
rho(W) <= rho(G)   whenever G is contained in W.
```

**That reverses the strategy.** The way to a small ρ is a *bigger* graph, not a
smaller one.

It was hidden while the cross-pair theorem was thought to apply to unions of
copies of G. The theorem is correct, but its hypothesis asks that `W − a − b`
be (k−1)-colourable for every non-adjacent cross pair — which for copies of G
means `G − a` must be 4-colourable, exactly the vertex-criticality now
retracted. So the bound `ρ ≥ 1357` for `G ∪ (G + t)` is **withdrawn**, and with
it the conclusion that every union here was dead before it was built.

Verified where ρ is computable by brute force: the Moser spindle has ρ = 7 at
four colours, and embedding it in a 13-vertex rotated union keeps ρ at 7 with
the same witness — never rising.

### Unioning copies drives ρ down to k + 1

Monotonicity gives `ρ(W) ≤ ρ(G)`, but ≤ is not <, and the strategy rests on the
difference. Measured at four colours, where ρ is cheap — Sa unioned with
rotated copies of itself through the half-Moser angle, each graph strictly
containing the last:

| copies | n | m | minimal ρ |
|--:|--:|--:|--:|
| 1 | 397 | 1974 | **7** |
| 2 | 619 | 3324 | **5** |
| 3 | 829 | 4638 | 5 |
| 7 | 1645 | 9558 | 5 |

**It drops**, from 7 to 5, and then holds. Five is one above the floor, since
ρ ≥ k always. So enlarging works — and works immediately: one extra copy
captures whatever rigidity there is, and further copies add nothing.

The five vertices are the interesting part. On `Sa ∪ rot(Sa)` they are
`[107, 208, 502, 568, 618]` — five points spanning seven edges in three
overlapping triangles, and **3-chromatic**: 208 can take 107's colour and 618
can take 502's. A 3-chromatic set of five points forces all **four** colours,
because of the 614 vertices around it. The same ambient mechanism as the seven
on Sa, now sharper: **ρ = k + 1 with a locally unremarkable set.**

> If five colours behave the same way, ρ falls to **6** — an order of magnitude
> below the 63 a core of three needs. That is the experiment the strategy now
> turns on, and at five colours it costs one hard UNSAT: assuming every
> selector is exactly the 4-colourability instance.

## Corrections to my own claims, kept rather than edited away

- **"Pressure > 2 at k = 5 *requires* the confined set to be 4-chromatic."**
  Not proven in either direction. A 3-colourable confined set does not by
  itself colour the whole graph, and pressure 3 could in principle come from
  deeper structure. It is the *local* mechanism — what the k = 4 construction
  runs on — and the degeneracy result bounds that mechanism, not the pressure.
- **"The auxiliary graph being 4-chromatic is the condition."** Measured wrong:
  χ(A) = 4 already on de Grey's Sa and the pressure at five colours is still 2.
  Only auxiliaries seeing *both* circle colours share a list.
- **Auxiliaries taken as cross-hexagon sums only.** A point one away from `u`
  and `v` is `u + v` for *any* pair on the circle; an intermediate fix then
  wrongly required `|u − v| = 1`. Both dropped most of the set, including the
  always-confined √3 points.
- **A hexagon family with `theta` alongside `theta/2`.** `CH² = CT` exactly, so
  it produced a coincident hexagon — the same mistake that caused a false
  positive earlier — and the guard skipped it silently. It now says so.
- **"Every union in this package was dead before it was built."** The
  cross-pair bound needs `G − a` to be 4-colourable, which is the retracted
  criticality. Withdrawn — and monotonicity says unions can only lower ρ.
- **"de Grey's G is 5-vertex-critical."** **False**, and it was load-bearing:
  G − 1420 is still 5-chromatic (UNSAT, 1581 s). Separability was measured and
  read backwards — it is a consequence of criticality, not a proof. Every
  conclusion drawn from it is withdrawn; the measurements themselves stand and
  are now unexplained.
- **"ρ(Sa,4) = 7 because Sa contains a Moser spindle."** The seven vertices
  induce five edges and are 3-chromatic with three isolated points. The
  forcing is ambient, and the converse of the subgraph theorem is false —
  which is the one piece of good news in this section.
- **"Every confined degree is even."** True on de Grey's configuration and
  false in general — 1276 of 9600 sampled orientations have an odd degree, and
  degree 5 occurs. It is a symmetry of that offset family.
- **A spurious degeneracy 4 at "60°."** Two hexagon offsets agreeing modulo
  60° are the *same* six points; a 1e-9 tolerance on the points missed a
  near-coincidence at 1e-7. The coincident-hexagon trap for the third time,
  now in floating point. The guard compares offsets, generously.
- **"The degeneracy result closes the route."** It covers de Grey's angle
  family, which is one curve; for three or more hexagons the space is
  continuous.
- **"Blocking is what a 6-chromatic candidate needs."** A pendant edge in a
  blocking direction blocks the graph and changes χ by nothing. Blocking is a
  precondition for rigidity to be *measurable*, never a bound.

## What has been ruled out so far

Recording failures is the point of a search log; these are real constraints on where
a proof can come from, not just wasted cycles.

**Plain balls are 4-colourable.** Every set of points reachable from the origin by at
most *s* unit steps drawn from {ω^a σ^m}, ω = e^{iπ/3} and σ = e^{i·arccos(5/6)}, was
found 4-colourable, up to **30 715 vertices and 315 222 edges** (radius 4). Since a
graph containing a non-4-colourable subgraph is itself non-4-colourable, this is
conclusive for those sets: they contain no 5-chromatic subgraph at all.

**No forced monochromatic pair at the origin.** The spindling argument needs a pair
(p, q) that *every* 4-colouring paints alike. Searching from the origin over all
spindle-able distances — d² ∈ {1/3, 5/9, 1, 7/3, 3, 13/3, 7, 71/9, 31/3} — found
none, in balls up to **82 357 vertices and 931 158 edges**. Forcing is monotone
under taking supergraphs, so each of these rules out every subgraph too.

**Why all of that failed — the field was wrong.** A ball of 82 357 vertices came
back 4-colourable. If de Grey's 1581-vertex graph were inside it, the ball could not
be. So it is not inside, and no amount of extra radius or compute was ever going to
put it there: the *generating set* was wrong, not too small.

Reading the construction in [de Grey 2018](https://arxiv.org/abs/1804.02385) says
why. His rotations are 2·arcsin(1/4) and 2·arcsin(1/8) — the spindles at distance 2
and 4 — plus π/2 ± arcsin(1/8). Their sines are √15/8, 3√7/32 and 3√7/8. So the
construction does **not** live in ℚ(√3, √11); it needs **√7 and √15 = √3·√5** too.

The filter that kept rotations inside ℚ(√3, √11) — the ones indexed by Eisenstein
norms — excludes precisely the two angles de Grey used. `rotation_joining(4)` and
`rotation_joining(16)` raise `ValueError` against the small field, which was correct
behaviour serving a false assumption. `hn/geometry.py` now carries `DEGREY_FIELD =
Field((3, 5, 7, 11))`, dimension 16, in which all of his rotations are exact and a
point at distance 2 rotated by 2·arcsin(1/4) moves by exactly 1. The general
multiquadratic `Field` meant this was a parameter change rather than a rewrite.

**No forced disjunction either.** The weaker three-copy hypothesis was then tested
across the six most central pivots of each ball and every spindle-able distance,
using the single-query separation test. In every case a 4-colouring existed that
separates the pivot from *all* targets at that distance at once — so no disjunction
over any subset is forced, and neither spindle applies. Balls up to 25 675 vertices
and 253 842 edges, searched this way.

Limitations worth naming rather than burying: the σ-exponent stays at |m| ≤ 1 because
|m| ≤ 2 overruns the vertex budget at these radii, pivots are drawn from the centre
outwards rather than exhaustively, and the target distances are capped at d² ≤ 40.

## Method

**The field.** Every coordinate lives in ℚ(√3, √11), represented as four rationals
over the basis {1, √3, √11, √33}. √3 builds the triangular lattice (ω = (1+i√3)/2);
√11 builds the Moser hinge (σ = (5+i√11)/6, the rotation by arccos(5/6) that carries
two points at distance √3 to distance exactly 1). Both have modulus 1, so any
product ω^a σ^m is a unit vector and sums of them are the reachable points.

Which rotations are available is a question the field answers: a spindle at squared
distance d needs sin = √(4d−1)/(2d) to be representable. Over the integers that
allows d ∈ {1, 3, 7, 19, 25, 37, 61, 91, …} — the centred hexagonal numbers
3k²+3k+1 always work, with sine (2k+1)√3/(2d) — and over the rationals more besides.

**Scale.** `Fraction` arithmetic is exact but caps out near 10⁴ points. Everything
in one search shares a denominator, so multiplying through turns generation into
int64 numpy: ~80 000 vertices and ~930 000 exactly-confirmed edges in well under a
minute. An overflow guard refuses the integer path rather than returning a wrong
answer, and `tests/test_fast_agrees.py` pins the fast path to the slow one.

**Spindling, automated.** If every k-colouring of G paints p and q alike, and ρ is
the rotation about p taking q to distance 1 from itself, then G ∪ ρ(G) has *no*
k-colouring: both copies force colour(p) onto q and ρ(q), which are adjacent. This
is why searching balls for a 5-chromatic subgraph finds nothing while spindling one
of those same balls can succeed.

**A third copy weakens what has to be forced.** Demanding an outright forced pair is
a lot to ask. Ask instead that every k-colouring tie p to *q₁ or q₂* — a disjunction,
much weaker, and therefore much likelier to be found. Three rotated copies then
suffice by pigeonhole: each copy forces one of the two, so two copies force the same
one, and their images of it share p's colour while being adjacent.

That last step needs the rotated images to be pairwise at distance 1, and the
geometry permits it at exactly one radius. Two such points fit on any circle of
radius ≥ 1/2; **three fit only on the circumcircle of a unit equilateral triangle**,
radius 1/√3, with the rotations at 120° and 240°. So d² = 1/3 is special, and cores
of size 3 or more are unusable — a fourth point pairwise at distance 1 does not exist
on a circle.

**One query per family.** Give each target q a selector asserting p and q take
disjoint colours and assume them all at once. SAT means some colouring separates p
from every target, killing every disjunction over that set in a single query rather
than O(|Q|²). UNSAT means the disjunction is forced, and the solver's UNSAT core,
shrunk by re-solving and single deletions, is the minimal forcing subset — whose size
says which spindle applies.

The same test run on a unit triangle shows exactly why k=4 is hard: with 3 colours
the triangle exhausts the palette and the centre is forced to repeat one of the
corners; with 4 colours a spare colour remains and nothing is forced at all.

## Running it

```bash
pip install python-sat numpy pytest
python -m hn.cli demo                                  # rebuild and certify chi >= 4
python -m hn.cli verify certificates/moser_spindle_no3coloring.json \
    --drat-trim /path/to/drat-trim
pytest tests/ -q

python scripts/search_forced.py        # forced pairs, two-copy spindle
python scripts/search_disjunction.py   # forced disjunctions, three-copy spindle
#   HN_K=4 searches for chi >= 5; HN_K=5 is the open problem
```

For real verification, build the checker from
[marijnheule/drat-trim](https://github.com/marijnheule/drat-trim) (`gcc -O2 -o
drat-trim drat-trim.c`). Without it, certificates still report the SAT result, marked
explicitly as unverified.

## Layout

| file | what |
|---|---|
| `hn/field.py` | exact arithmetic in ℚ(√d₁,…,√d_k) |
| `hn/geometry.py` | points, rotations, the exact distance-1 predicate |
| `hn/graph.py` | unit-distance graphs, k-core and component reductions |
| `hn/generate.py` | vertex sets: lattice balls, reachable sets, rotation families |
| `hn/fast.py` | the int64 path — generation, complete edge finding, overflow guard |
| `hn/coloring.py` | SAT encoding, k-colourability, UNSAT-core minimisation |
| `hn/spindle.py` | forced pairs and disjunctions; two- and three-copy spindles |
| `hn/certify.py` | certificate creation and independent verification |

## A gradient, and what it measured

The search was blind for most of a day. Asking a SAT solver "is this pair forced?"
returns yes or no, so a sweep is a run of independent coin flips with no sense of
getting warmer — which is why 29 930 separation queries taught us nothing beyond
"not that one either".

The solver was measuring the missing quantity all along. A pair separated with zero
conflicts is wide open; one costing thousands is nearly forced, since almost every
colouring ties those vertices together and the solver had to work to find an
exception. `SeparationDifficulty` reads it off.

**Controlled against size.** A larger formula can cost more conflicts for no reason
but its size. Adding a translate 100 units away doubles the vertex count and adds no
constraint between the copies: score 88 → 129, a factor of 1.5. A genuine tightening
of the same size reaches 4216, a factor of 48. The score tracks constraint.

**Calibrated at k=4**, where the answer is known. Nested balls of de Grey's graph:

| radius | vertices | score |
|---|---|---|
| 1.0 | 48 | 0 |
| 1.5 | 210 | 4 |
| 2.0 | 534 | 19 |
| 2.5 | 915 | **2932** |
| 3.0 | 1302 | **forced** |

It does not saturate. It sits flat, explodes by two orders of magnitude, and crosses
on the next step — at d² = 1/3, the radius the geometry and the gradient had each
singled out independently.

**Localisation was wrong.** Tightening the whole graph doubles the vertex count every
round, so the plan was to tighten only a ball around the hardest pivot — forcing being
a local question. Run side by side, the tight radius saturates while the global one
keeps climbing:

| round | radius 1.6 | radius 3.0 |
|---|---|---|
| 1 | 88 | 67 |
| 2 | 262 | 2110 |
| 3 | 2604 | 22 697 |
| 4 | 2882 | — |

The pair under test is local; what hardens it is not. So the compute wall that
localisation was meant to dodge is still there, and the dodge does not work. A blind
sweep could not have told these two runs apart at all.

## The upper bound, and why searching it is closed

Everyone repeats that lowering the upper bound needs an infinite object and so
cannot be searched. That is false for *periodic* colourings — Isbell's 7-colouring
is periodic, one hexagon repeated — and a periodic colouring is determined by a
finite fundamental domain.

So: tile by a lattice, cut the fundamental domain into cells, and forbid two cells
sharing a colour whenever a unit distance between them is *possible*, over every
lattice translation. Closed cells make that conservative, so SAT yields a genuine
colouring while UNSAT rules out only that lattice at that resolution.

It calibrates. A first attempt with cells of diameter 0.35 came back UNSAT even at
k=7, which the encoding must satisfy — too coarse, since cells of diameter d forbid
the whole band [1−d, 1+d] rather than the circle. Measuring the slack in the known
colouring fixed the resolution: with hexagons of circumradius 0.45 the same-colour
distances avoid [0.8953, 1.2256], so cells under 0.105 fit. On the index-7
sublattice with 28 cells a side, 784 cells and 78 792 constrained pairs, a
7-colouring is found in 0.7 s.

**And it cannot reach six, by a theorem rather than by a compute limit.** Cell-based
colourings are map-type colourings with polygonal regions, and those need at least
seven colours: Woodall (1973) and Townsend (1981) give six, G. Sokolov and V. Voronov
([arXiv:2502.01958](https://arxiv.org/abs/2502.01958)) raise it to seven for maps
whose boundaries are not arcs of unit circles, with arbitrary polygons as a
corollary. Any discretisation into cells lands squarely inside that.

Which is worth knowing precisely because of the exception the theorem is careful to
state. Boundaries that *are* arcs of unit circles are not excluded. So a 6-colouring
of the plane, if one exists, cannot have polygonal colour classes — it needs curved
boundaries of radius exactly 1, or non-measurable ones. No grid will ever find it.

Recorded here so the next person does not spend the afternoon on it, as this did.

## What the literature already had

Read after the fact, which was the wrong order:

- **Forced monochromatic pairs are standard.** Parts calls them *mono-pairs* and
  builds 5-chromatic graphs from "cycles connecting two or more mono-pairs and one
  unit edge", closed by a pigeonhole argument. The core of the spindle lemma here
  is established work. What is not written down in that form is the conflict-graph
  and independent-transversal statement, which systematises an idea that already
  existed rather than introducing one.
- **The order bound is classical.** (ℤ/n)* has exponent 2 exactly when n | 24.
- **No consensus on the answer.** Polymath16 participants split between 5 and 6.
- **Scale.** Parts derived N = 6906 as a bound tied to 6-colourability, which says
  something about the size of the object being hunted.

## An unexplored field

One lead from that thread has not been followed. Philip Gibbs notes that 5/3 is
monochromatic with the origin in any homomorphic 5-colouring, since 5/3 = η² + (−η)²
in ℤ[ω₁, ω₃]. Spindling that point needs |5/3|² = 25/9, whose rotation
(34.9152°, cos 41/50) has sine 3√91/50 — so it lives in **ℚ(√7, √13)**, a field that
appears nowhere in the sources read here. Everything in the literature sits in
ℚ(√3, √11), with √5 and √7 added for de Grey's rotations.

The caveat that keeps this a lead rather than a result: Gibbs' observation concerns
*homomorphic* colourings, a restricted class, and forcing there does not imply
forcing in general.

## Slack: why the difficulty jumps where it does

A unit-distance graph in the plane has clique number **3**. Four points pairwise at
distance 1 would be a regular tetrahedron, which does not fit in two dimensions.

Define the **slack** of a colouring problem as s = k − 3, and let **f(k)** be the
number of vertices in the smallest unit-distance configuration containing a pair
forced monochromatic under k colours.

At **s = 0** a triangle exhausts the palette, so forcing is *local*: two triangles
sharing an edge already do it. f(3) = 4, which meets the trivial bound f(k) ≥ k + 1
(with n ≤ k, colour everything differently) **exactly**.

At **s ≥ 1** no local configuration exhausts anything — a spare colour always
remains — so forcing has to be assembled combinatorially across many vertices, and
f jumps. The same four vertices force nothing at k = 4, and neither does the
seven-vertex Moser spindle.

| k | slack | f(k) | settled |
|---|---|---|---|
| 3 | 0 | **4** (tight) | trivial |
| 4 | 1 | measured by `scripts/measure_fk.py` | 1961 |
| 5 | 2 | > 1581 here | 2018, 57 years later |
| 6 | 3 | — | open |

**Measured, and then corrected.** Minimising from a ball known to carry forcing
gives a 359-vertex configuration in which the pivot is forced monochromatic with
*something* at d² = 1/3. The first reading of that was that spindling it would give
a 5-chromatic unit-distance graph on ≤ 717 vertices, which is wrong: the forced
object is a **disjunction over 34 targets**, not a pair. Spindling a disjunction of
size r needs r+1 rotated images pairwise at distance 1, and a circle holds at most
three. So that configuration is not spindle-able at all, and no bound on the
5-chromatic record follows from it.

**What that correction reveals is more useful than the claim was.** Forcing at k = 4
is not absent — it is the wrong *shape*. It appears as a wide disjunction, and the
spindle needs a narrow one: core size 1, or size 2 at exactly d² = 1/3. That gap
between "forcing exists" and "forcing is usable" is the real obstruction, and it
explains why de Grey's and Parts' constructions are elaborate rather than a single
spindle of some forced pair.

**Why the core stays wide: symmetry.** On the measured configuration the forced
core is 34 of 36 targets, and all 36 form a closed orbit under the 60° rotation
about the pivot — every one maps to another. A colouring argument cannot single
out targets that a symmetry permutes, so symmetry sets a floor on how narrow a
core can get.

That rotation is not a full automorphism: 280 of 359 vertices land back in the
graph, not all of them. And that partial asymmetry is exactly what bought the two
exclusions taking 36 down to 34. **Asymmetry buys exclusions; symmetry blocks
them.** Getting to 2 needs 32 more.

Which indicts the tightening used here for most of a day. Unioning a graph with
copies of itself rotated about the *same* pivot **raises** symmetry, pushing the
core the wrong way — the effort score climbed while the quantity that decides
anything could not move. de Grey's construction is asymmetric on purpose, two
different rotations about an off-centre pivot, and this is what that is for.

**Asymmetric tightening narrows it.** Acting on that, tightening about pivots
*other* than the forcing one — breaking its symmetry instead of reinforcing it —
moves the number that symmetric tightening never touched:

| round | vertices | forced core |
|---|---|---|
| start | 359 | **34** |
| 1 | 634 | **22** |
| 2 | 987 | **13** |

Twelve exclusions, then nine, where a day of symmetric tightening held it at 34
while the effort score climbed through 88, 2110, 22 697.

**And it saturates at 11.** Carried on, the descent goes 34, 29, 24, 21, 17, 14,
12, 11 and then stops dead. The first suspicion was exhausted candidates — each
round took the eight highest-degree vertices as pivots, which after seven rounds
are the same eight — so the search was rerun with **32 candidates sampled across
the whole degree range**. Two further rounds returned 11 from all 32.

That refutes the exhaustion explanation and settles the number: **11 is the floor
of this construction, not an artefact of where it was looking.** The mechanism is
real — two thirds of the way down from 34, where symmetric tightening moved nothing
at all — and its reach stops well above the 2 a spindle needs.

**Why 11, structurally.** Two points on the circle of radius 1/√3 are at distance
1 exactly when they are 120° apart. The eleven surviving targets sit at

```
 38.55  98.55  158.55  218.55  278.55  338.55     six, step 60°
    69.6  129.6  189.6  249.6  309.6              five, step 60°
```

— two interleaved six-fold orbits, 31.05° apart. Within an orbit there are
120° pairs; **between the orbits there are none**, since 31.05 + 60k is never 120.
The two families place no constraint on each other, so an independent choice always
exists and no number of rotated copies makes the spindle lemma fire. The floor is
the orbit structure, not the copy count.

Finding that also turned up a restriction the lemma never needed. It says every
chosen image carries the pivot's colour, so *any* adjacent pair among them is a
contradiction — including one arising from two **different** targets. The
implementation compared only images of the same target. Lifting that adds 30
cross-target conflict edges against 33 same-target ones here, so it is a real
strengthening; it still does not block, for the orbit reason above.

**The mechanism is real; the metric for it is not.** The obvious measure — what
fraction of vertices the rotation about the forcing pivot still preserves — does
not predict which tightening works, and is anti-correlated in round 2: the winning
candidate (core 13) was the *most* symmetric of the five by that measure, and the
least symmetric stayed at 22. Particular positions win repeatedly; an aggregate
quantity does not explain why. Recorded as a mechanism without a metric rather
than dressed in an explanation that fits.

Scope: this is at k = 4, which is settled territory. It is a proof of mechanism,
not the prize. Applying it at k = 5 needs forcing to exist there first, and on de
Grey's graph 29 930 queries found none — there is no core to narrow until one
appears.

It also replaces the search objective. Chasing effort asks "how hard is this pair to
separate"; the quantity that actually has to move is **the size of the minimal
forced core**, which must reach 2. Here it sits at 34.

The gap f(k) − (k+1) is what the plane's missing K₄ costs, and the history of the
problem is that gap widening. The anchors are pinned in `tests/test_slack.py`; the
clique bound is elementary and f(3) = 4 is immediate, so what is worth anything
here is f(4) as an actual number, which decides whether a search reaching ten
thousand vertices is close to s = 2 or missing orders of magnitude.

Forcing and chromatic number are not the same thing — the Moser spindle is
4-chromatic while forcing nothing at k = 4 — and the framing is about f, not χ.

## Every generator in the package symmetrises

A minimal forced core has to reach 2. Asymmetric tightening floors it at 11, and
the reason turned out to be upstream of the tightening: **the search space was
symmetric by construction.** `hex_ball` is the six-fold triangular lattice by
definition. `walk_ball` steps along the sixth roots of unity. de Grey's own `Sa`
is, in his words, "all points obtained by rotating S about the origin by multiples
of 60 degrees and/or negating their y-coordinates" — a twelve-element group
applied deliberately.

That is not a flaw in those constructions; symmetry is what makes them tractable
to state and to verify. But it means every configuration examined here was a union
of orbits, and the 11 surviving core targets confirm it: they sit at 38.55 + 60k
and 69.6 + 60k, two interleaved six-fold orbits 31.05 degrees apart, with no
cross-orbit pair at 120 degrees. A core of 1 or 2 cannot be a union of six-fold
orbits. The object was excluded by the generator, not by the mathematics.

`scripts/asym_grow.py` drops the group: it accretes points at distance 1 from a
Moser-spindle seed and never symmetrises. The first version attached at random and
traded one structural defect for another — 699 vertices with 1070 edges, average
degree 3.06 against de Grey's 9.97, and a sparse graph forces nothing because it
colours with room to spare. Sampling a pool of candidate attachments and keeping
whichever lands adjacent to the most existing points fixes that: 499 vertices,
2453 edges, average degree 9.83, matched to de Grey's graph while staying
asymmetric.

Still no forcing at k = 5. But the comparison is finally a fair one — the earlier
negatives were measuring graphs too loose to force anything, not graphs too
symmetric.

## The ceiling was the field, and the number is 24

The narrowing programme needed a forced core of 2 and stalled at 11. It was
not the search that failed.

Targets at one distance from the pivot put every rotated image on a single
circle, and a point of a circle lies at unit distance from at most two of its
points, so the unit-distance graph on the distinct images has maximum degree 2
-- a disjoint union of paths and cycles. Bipartite pieces never trap, since one
side is an independent set meeting every copy, so blocking lives entirely in
the odd cycles, and an odd cycle `C_q` traps at most `(q+1)/2` targets.

Which odd cycles exist is a question about the field. A rotation of order `n`
needs `zeta_n` inside `K(i)`; for multiquadratic `K` that Galois group is an
elementary abelian 2-group, which forces `(Z/n)*` to be one too, and that
happens exactly when **n divides 24**. The odd divisors of `24 = 2^3 * 3` are 1
and 3. Over any multiquadratic field, on any circle, with any number of copies,
**the only odd cycle available is the triangle** -- and a triangle traps 2.

de Grey's field is `Q(sqrt3, sqrt5, sqrt7, sqrt11)`. Every configuration
examined here lives in a multiquadratic field. The ceiling arrived with the
arithmetic, before any searching started.

One measurement corrected the first version of this. Conflict-graph degrees
grow 4, 10, 22, 46, 94 as copies are added and look like an escape; that is
multiplicity. At squared distance 1/3, 384 images collapse onto 12 distinct
points, and among distinct points the degree is 2 at every copy count tried.
`tests/test_transversal.py` pins it.

### Niven closes it, elementarily

There is a second bound, and it is the one that actually bound every search
here. Trapping needs the images to close into a cycle, so the angle must be
commensurable with `2 pi`; and `cos t = 1 - 1/(2 d^2)` is rational exactly when
`d^2` is. **Niven's theorem** allows only `0, ±1/2, ±1` as rational cosines of
rational multiples of `pi`, so a rational squared distance admits a
finite-order rotation at just four values:

| `d^2` | angle | cycle | traps |
|------:|------:|------:|------:|
| 1     | 60°   | 6  | 0 |
| 1/2   | 90°   | 4  | 0 |
| 1/3   | 120°  | 3  | **2** |
| 1/4   | 180°  | 2  | 0 |

At every other rational `d^2` the images form a path -- bipartite -- and
nothing is trapped at all, over any field, with any number of copies.

Twelve call sites in this package skip a target whose squared distance is
irrational: four in `hn/spindle.py` and eight across `scripts/`. **Every search
run here was inside a space capped at 2 before it started**, and no choice of
field would have rescued it. The escape needs targets at an *irrational*
squared distance, `1 / (4 sin^2(pi t/n))` for an `n` with an odd divisor of at
least 5 -- which is also, independently, where the Galois bound above stops
applying.

### A hierarchy of magic circles

Closing the images into a cycle at all pins the radius. Adjacency joins images
`beta = 2 arcsin(1/2d)` apart, and that is `t` rotation steps only when
`cos beta = 1 - 1/(2d^2) = cos(2 pi t/n)`, so

    d = 1 / (2 sin(pi t / n)).

Each rotation order owns a radius, and targets anywhere else see a path and
cannot be trapped at all.

| order | radius | traps |
|------:|-------:|------:|
| 3  | 0.5774 = 1/sqrt3 | 2 |
| 5  | 0.8507 | 3 |
| 7  | 1.1524 | **4** |
| 9  | 1.4619 | 4 |
| 11 | 1.7747 | **5** |
| 13 | 2.0900 | 5 |
| 15 | 2.4049 | 4 |

`n = 3` is the circle where two points are adjacent exactly when they are 120
degrees apart -- the one every spindle argument in the literature is built on,
and the only one `n | 24` permits.

The capacities are computed, not read off the independence number. An earlier
version of this table claimed `(n+1)/2` -- 8 at order 15, 11 at order 21 -- and
that is wrong from length 9 upwards. The copies are the `n` rotations of the
cycle, so their image sets are the `n` shifts of the target set `T`, and a
colouring escapes when some independent set `S` of `C_n` meets every shift,
which happens exactly when `S - T = Z_n`. Blocking means no independent `S`
covers, and that is stricter than `S` merely being large. **Capacity does not
grow with the cycle: it peaks at 5 and comes back down**, because a longer
cycle also has larger independent sets and covering gets easier faster than
trapping does. Past length 15 the enumeration stops being affordable, and
`trapping_bound` raises rather than guessing.

`hn/cyclotomic.py` builds points where the arithmetic is different: `Z[zeta_n]`,
where `|z| = 1` forces `z conj(z) = 1` exactly, so Kronecker makes `z` a root of
unity and the unit steps are precisely the `2n` elements `±zeta_n^k`. `n = 3` is
the Eisenstein lattice everything here was built from: 6 steps, capacity 2.

It is not yet a construction. `Z[zeta_15]` gives 30 unit steps and keeps unit
triangles, so the plane's clique number survives, and a three-step walk is
3901 vertices at average degree 11.4 -- denser than de Grey's graph. It is also
**3-chromatic**, because `sqrt11` is not in `Q(zeta_15)` and so no Moser spindle
lives there. Richer arithmetic on its own buys nothing; what the theory asks for
is the compositum, a field holding both the spindles and an odd-order rotation.

## Ramification decides which magic circles exist

A unit step satisfies `u conj(u) = 1`, so at any prime `P` that complex
conjugation fixes, `2 v_P(u) = 0` and `v_P(u) = 0`. Every point reachable from
the origin by unit steps then has `v_P >= 0`, and so does every squared
distance inside one connected component.

The order-`n` magic radius squared is `1/((1 - zeta_n)(1 - zeta_n^-1))`. For
`n` a prime power that is the ramified prime above `p`, so the radius has
valuation `-2` and lies outside reach. Measured, and it is what every
disconnection all day was saying: the pivot's component held 1306 of 5017
vertices and **none** of the 11-gon, and 36481 points reached nothing one step
from a pentagon vertex.

The way out is for the prime to split with conjugation swapping the factors --
and that is exactly what the classical construction is. 3 splits in
`Q(sqrt(-11))` since `-11 = 1 mod 3` is a residue, `(1 + sqrt(-11))/2` has norm
3, and its quotient by its conjugate is `(-5 + sqrt(-11))/6`: **the Moser
rotation, up to sign**. `|1 - rho|^2 = 1/3` exactly, so `1 - rho` sits on the
classical magic circle two steps from the origin. The spindle's angle was never
chosen -- it is the split-prime quotient at 3.

`15` is not a prime power, so `1 - zeta_15` is a unit, the radius is an
algebraic integer, and nothing forbids it. Counting points on each circle in
one ball, at depth 3:

| order | prime power? | points found | capacity |
|------:|:------------:|-------------:|---------:|
| 3  | yes, ramified | 4  | 2 |
| 5  | yes, ramified | **0** | 3 |
| 15 | no, unit      | **30** | **4** |

### How close it gets, and where it stops

Over `Q(zeta_15)(sqrt(-11))` -- degree 16, the smallest field with `omega` for
the triangles, `zeta_5` for the rotations, `sqrt5` for the radius and
`sqrt(-11)` for the spindle -- the order-15 circle carries two full orbits of
the order-15 rotation, and at `k = 3` the pivot's colour **is** forced onto an
orbit. Off-centre balls take the minimal core from the full orbit of 15 down to
**5**. The capacity is 4.

Five is not four, and the shortfall is structural rather than a matter of
searching harder. The core comes out as five *consecutive* positions of the
15-cycle, and an arc of five never blocks: `S = {0, 5, 10}` is independent and
meets every 5-arc. Of the 1365 four-subsets of `C_15` exactly **45 block**, in
three classes up to rotation -- gaps `(1,2,10,2)`, `(2,3,4,6)`, `(2,6,4,3)` --
and none of the 45 is forced on either orbit.

### One order, a family of circles -- and the same answer on all of them

Adjacency on the circle need not be one step of the rotation. At `t` steps the
radius is `1/(2 sin(pi t/n))` and the cycle is `C_{n/gcd(n,t)}` taken in the
order `0, t, 2t, ...`, so the *same angular arc* lands on a different subset of
the cycle. At `n = 15` the family is:

| t | radius | cycle | capacity | points found |
|--:|-------:|:-----:|---------:|-------------:|
| 1 | 2.4049 | C₁₅ | 4 | 30 |
| 2 | 1.2293 | C₁₅ | 4 | 30 |
| 3 | 0.8507 | C₅  | 3 | **0** — the order-5 radius, ramified |
| 4 | 0.6728 | C₁₅ | 4 | 30 |
| 5 | 0.5774 | C₃  | 2 | 4 — this is `1/sqrt3`, the classical circle |
| 7 | 0.5028 | C₁₅ | 4 | 30 |

The theory falls out of the table twice over: `t = 5` reproduces the classical
`1/sqrt3` circle with its capacity of 2, and `t = 3` is the order-5 radius with
**no points at all**, exactly as ramification predicts.

The four capacity-4 circles have genuinely different radii and different point
sets, and **all four give the same minimal core: the angular arc `[0,1,2,3,4]`**.
Relabelling by the cycle turns that arc into `[0,1,2,8,9]`, `[0,1,4,8,12]` and
`[0,7,9,11,13]` — four different shapes, none of them forced down to four.

So the forcing is *angularly local*: the constraint reaches the pivot from its
own neighbourhood, which sees a bounded range of directions, and a blocking
subset needs its targets spread around the circle. That is a shape mismatch, not
a size one, and it does not look like something a bigger ball fixes. Bigger, in
fact, is worse: raising the cap to 120000 vertices left 20 points on the circle
and **no complete orbit**, because a truncated breadth-first frontier cuts
orbits in half.

At `k = 4` there is no forcing at all in this field: 55363 vertices at average
degree 12.6, separable. Forcing at four colours needs a construction of de
Grey's kind, not a ball.

## A whole avenue, closed with a reason

Every search here chases one binary fact, and until it turns up there is
nothing to show. There is a continuous quantity giving the same conclusion,
and every finite graph reports a value for it.

Let `S` be measurable, avoiding distance 1, of upper density `d`, and `G` a
finite unit-distance graph on `n` vertices. Average over rigid motions: the
expected size of `sigma(V) ∩ S` is `n d`, and that intersection is independent
in a copy of `G`, so it never exceeds `alpha(G)`. Hence

    m_1(R^2) <= alpha(G) / n

for every finite unit-distance graph, and five measurable classes covering the
plane force one of density at least `1/5`. So a single `G` with
`alpha/n < 1/5` would give `chi_m(R^2) >= 6`, from one independent-set
computation.

**It cannot happen.** Croft's 1967 construction (H. T. Croft, *Incidence incidents*,
Eureka 30 (1967) 22–26) is a measurable 1-avoiding set
of density about `0.2293`, and averaging runs the other way too: that forces
`alpha(G)/n >= 0.2293` for *every* finite unit-distance graph. Since
`0.2293 > 1/5`, no graph ever brings the ratio under `0.2`, and the most this
argument can yield is `1/0.2293 = 4.36` — `chi_m >= 5`, which is already known
(K. J. Falconer, J. Combin. Theory Ser. A 31 (1981) 184–189).

### Every fractional method is blind to this problem

The same set closes more than one avenue. Translate Croft's independent set of
density `m_1` over the isometry group: the copies cover every point equally, so
weighting them is a *fractional colouring* of total weight `1/m_1`. Hence

    chi_f(R^2) <= 1 / m_1 <= 1 / 0.2293 = 4.36 < 5.

The fractional chromatic number of the plane is **below five**. This bound is not
new: it is R. Hochberg and P. O'Donnell's (*A large independent set in the unit
distance graph*, Geombinatorics 2(4) (1993) 83–84). Every LP and
SDP relaxation is bounded by `chi_f`, so no relaxation can see `chi >= 6`. *[Corrected 9 October 2026: this
sentence said "cannot see `chi >= 5`", which is wrong. Since `chi >= ⌈chi_f⌉`, a fractional bound `chi_f > 4`
gives `chi >= 5`, and Dúcz and Varga (arXiv:2606.28157) proved `chi_f(R^2) > 4`. The rest of the paragraph is about
reaching five for `chi_f`, which stays out of reach.]* That is why de Grey's 2018 result had to be an integral
combinatorial argument, and why the LP line, which has kept advancing (to
`chi_f(R^2) >= 4`: M. Matolcsi, I. Z. Ruzsa, D. Varga, P. Zsámboki,
[arXiv:2311.10069](https://arxiv.org/abs/2311.10069)), cannot reach five, however
much computation it is given. **The only route to six is integral.**

### And what that says about the object being searched for

Turned around, the same bound is a fact about the target rather than about the
method. `alpha(G)/n < 1/5` would give `chi(G) >= 6` outright, with no measure
theory at all: a 5-colouring splits `n` vertices into five independent sets and
one of them has at least `n/5`. Croft's bound says no unit-distance graph ever
qualifies.

So **a 6-chromatic unit-distance graph has independent sets of at least
`0.2293 n`**, and five of them cover at least `1.1465 n` -- more than the whole
graph, with room to spare. Whatever stops such a graph from 5-colouring, it is
never counting. It has to be structure, and the classes have to fail to fit
together for reasons no cardinality argument can see.

Recorded rather than dropped, because knowing why an avenue closes is worth as
much as a search that fails quietly inside it. The ceiling here is a
construction, not a shortage of computation, and `tests/test_density.py` pins
it. The Moser spindle's `2/7 = 0.2857` and the published `m_1 <= 0.2470`
(Ambrus, Csiszárik, Matolcsi, Varga, Zsámboki, Math. Program. 207 (2024) 303–327, by Fourier methods rather
than from a graph) sit between the two.

## The gate: every 6-chromatic unit-distance graph is blocked

The blocking machinery was, until now, a thing running alongside the chromatic
number rather than under it. One line puts it underneath.

A **coset colouring** is a homomorphism `phi` from the edge module `M` to
`Z/n` that is nonzero on every edge vector. The vertices of a connected
unit-distance graph all lie in `v0 + M`, so colouring `v` by `phi(v - v0)` is
well defined, and adjacent `u, v` get `phi(u - v) != 0` — different colours. So
a coset colouring with `n` colours *is* an `n`-colouring, and `chi <= n`.
Contrapositive, at `n = 5`:

> **Every 6-chromatic unit-distance graph is blocked.**

Blocking is therefore the **first necessary condition** for `chi >= 6` — a gate
every candidate has to pass before any colouring argument begins. `phi` is
propagated along a spanning tree of `Sa` in `tests/test_homcol.py` and checked
on all 3938 edges, so the gate is walked, not asserted.

And the only 5-chromatic graph anyone has **fails it**. de Grey's `G` lives
over `Q(sqrt3, sqrt5, sqrt7, sqrt11)`, and a multiquadratic field provably
never blocks. Not "has not been shown to block": cannot.

### The first 5-chromatic blocked graph

Let `w` run over the unit steps of `Q(zeta_7)` of denominator exactly 29 — 29
being the least rational prime that splits completely there, which is what
makes those steps the cheapest blocking ones — and set

    U = G u {w.G},    each w.G the rotation of G about the origin by w.

`chi(U) >= 5` because `U` contains `G`. For the blocking, two levers:

* it is **monotone** in the direction set, so a blocking *subset* suffices;
* it is **invariant under a global rotation**, because `phi -> phi . u` is a
  bijection between the homomorphisms out of `uM` and those out of `M`
  preserving which vectors go to zero.

`G` contains a rotated copy `r.Y` of `Y`, and `Y` keeps all six hexagonal unit
edges at the origin — de Grey deletes only `(1/3, 0)` and `(-1/3, 0)`, and the
origin is measured here to have 60 neighbours, `(+-1, 0)` and
`(+-1/2, +-sqrt3/2)` among them. So `U`'s directions contain
`r.{w . zeta_6^k}`, which blocks exactly when `{w . zeta_6^k}` does — and that
set, 50 generators times the six sixth roots, **blocks**:

    300 directions, all projectively distinct, no coset 5-colouring

So `U` is **5-chromatic and blocked**: the first graph that is both, and the
first to pass the gate. Stated for what it is — `U` is not claimed to be
6-chromatic, and nothing above says it is.

It is also, as it turns out, the only object here that meets **every**
necessary condition known for a sixth colour. Its directions contain
`r·{w·zeta_6^k}`, which is the denominator-29 set up to a global rotation, and
that set blocks at `n = 2, 3, 4` **and** `5` while surviving the Cayley screen
at every modulus from 5 to 20. Rotation preserves blocking at every `n`, so
`U` inherits all of it.

### Every triangle of unit steps is a 60-degree pair

`|u| = |v| = |u - v| = 1` expands to `u.vbar + ubar.v = 1`; with `t = u.vbar`
that is `|t| = 1` and `t + tbar = 1`, so `t` is a primitive sixth root of
unity. Hence `u = zeta_6^{+-1} v` for **every** triangle of unit steps.

Two consequences. A `zeta_6`-closed step set carries triangles whatever its
denominators — and `zeta_6` is a unit at 29, so the denominator-29 steps are
closed under it and support 300 such pairs. The blocking directions are not a
rigidity-free fringe. And the rhombus is pinned: its tip is `u + zeta_6 u`,
with `|u + zeta_6 u|^2 = 2 + 1 = 3` — always `sqrt3`, whatever `u` is.

### Why the blocking keeps dying: the spindle is unique

A Moser spindle is two rhombi sharing an apex, tips at `sqrt3` by the identity
above, joined by a unit edge. If the arms are the rhombi on `u` and on `v`,
the closing edge has length `|u - v| sqrt3`, so

    |u - v|^2 = 1/3,   u.vbar + ubar.v = 5/3,   v = rho^{+-1} u,
    rho = (5 +- sqrt-11)/6.

**No freedom at all.** The arm rotation is a single algebraic number and the
spindle is unique up to isometry. With rotation invariance, one measurement
settles the whole class — and the measurement says the spindle admits a coset
5-colouring. Its 14 projective directions are not enough. So

> **No 7-vertex 4-critical unit-distance graph blocks.**

Which is exactly why the blocking keeps evaporating. Hang 144 rotated copies
of the spindle together and the union is 367 points, 671 edges, 427
directions, `chi = 4`, **blocked** — every edge a spindle edge, not a pendant
in sight. Then strip it to a 4-critical subgraph and what is left is

    7 points, 11 edges, 7 directions — one spindle, and not blocked.

The copies are each 4-chromatic alone, so the core keeps one and discards the
rest. That is the obstruction, and it sharpens the whole programme to a single
question:

> **Can a critical unit-distance graph block?**

A lower bound on what that would take: blocking at `n = 5` is covering
`PG(r-1,5)` by the hyperplanes `d-perp`, and the cheapest cover of a
projective space over `F_q` is a pencil of `q+1` hyperplanes through a fixed
codimension-2 subspace. So a blocked graph has **at least six edge
directions**, and six suffice only when their reductions mod 5 span a rank-2
space and occupy all six points of that projective line. Weak, but the right
shape: blocking is about how the directions sit mod 5, not how many there are.
The spindle has 14 and fails; the denominator-29 set has 300 and succeeds.

## Blocking is decided by the field — a necessary condition on `chi >= 6`

Every 6-chromatic unit-distance graph is blocked. So it is worth knowing which
fields *can* block, and the answer turns out to be arithmetic, decidable in
advance, and to rule out nearly everything anyone has built in.

Reduce mod 5. Let `K` be the field generated by the edge vectors, `sigma` its
complex conjugation, `F = K n R` the real subfield. When the edge module `M`
is 5-maximal, a coset 5-colouring is an `F_5`-linear functional on

    A = O/5 = prod_i F_{5^{f_i}},      sum f_i = [K:Q]

nonzero on every edge vector. Edge vectors are unit steps, `u.sigma(u) = 1`, so
they reduce into

    N = { x in A : x.sigma(x) = 1 },

and Hilbert 90 says every element of `N` lifts — `N` is exactly the set of
reductions available. Scaling the graph by `lambda` is a linear automorphism of
`A` permuting hyperplanes, so the question is scale-free: **a graph blocks only
if `N` meets every hyperplane of `A`.**

**The orbit-wise reduction.** `sigma` permutes the factors of `A`, and
`x.sigma(x) = 1` is componentwise, so `N` factors along the `sigma`-*orbits*:
`N = prod N_i`. A functional supported on one orbit and zero elsewhere takes
exactly that orbit's value. Hence

> if **one** orbit admits a functional nonzero on all of its `N_i`, the whole
> field admits one, and **no graph over `K` blocks** — whatever its size.

So blocking needs *every* orbit to block alone, and an orbit is one number: the
residue degree `f`, with `sigma` either fixing the prime (`f` even, `sigma` the
involution `Frob^{f/2}`) or swapping a conjugate pair. Every type of degree 2,
4, 6 and 8 was decided by exhaustion over `A`:

| orbit | `\|N\|` | hyperplanes missing | blocks |
|---|---|---|---|
| fixed `f=2` | 6 | 3 | no |
| fixed `f=4` | 26 | 13 | no |
| fixed `f=6` | 126 | 0 | **yes** |
| fixed `f=8` | 626 | 0 | **yes** |
| swapped `f=1` | 4 | 4 | no |
| swapped `f=2` | 24 | 12 | no |
| swapped `f=3` | 124 | 0 | **yes** |
| swapped `f=4` | 624 | 0 | **yes** |

A `sigma`-fixed prime of degree `f` lies over a prime of `F` of degree `f/2`; a
swapped pair lies over one of degree `f`. The four that block are exactly the
four of **residue degree at least 3 over `F`**. So:

> **Theorem.** Let `Gamma` be a unit-distance graph whose edge module is
> 5-maximal and whose edge vectors are integral at 5. If **either** `K/F`
> ramifies at some prime above 5, **or** some prime of `F = K n R` above 5 has
> residue degree at most 2, then `Gamma` has a coset 5-colouring, and
> `chi(Gamma) <= 5`.
>
> **Corollary.** Every 6-chromatic unit-distance graph has `K/F` unramified
> above 5 **and** residue degree at least 3 at every prime of its real
> subfield above 5 — every residue field of `F` at 5 has at least **125
> elements**.

The integrality hypothesis is automatic when every prime above 5 is
`sigma`-fixed: then `2 v_p(u) = v_p(u.sigma(u)) = 0` for every unit step.

**The ramified half has its own one-line proof.** Suppose `K/F` ramifies at a
prime `p` above 5. Then the residue extension is trivial, so `sigma` — which
generates `Gal(K/F)` — acts trivially on `O/p`, and a unit step's
`x.sigma(x) = 1` reduces to `xbar^2 = 1`. So `N mod p` is contained in
`{+1, -1}`: **two elements**. Compose `A -> O/p` with any `F_5`-functional
`psi` having `psi(1) != 0` and every element of `N` lands on `+-psi(1)`, never
on `0`. A coset colouring exists, so no graph over such a `K` blocks.

Ramification of 5 in `F/Q` by itself changes nothing — only the residue degree
does. Checked by exhaustion in three cases where `K/F` is ramified above 5:
`Q(zeta_5)` (11 of 156 hyperplanes miss `N`), `Q(zeta_15)` (3 of 97656) and
`Q(zeta_20)` (4 of 97656). Each was predicted unable to block before it was
computed.

### What it rules out

It **subsumes the multiquadratic result**. A multiquadratic field has
elementary abelian Galois group, so every decomposition group is cyclic of
order at most 2, so `f <= 2` and the residue degree over `F` is 1 — below the
bound, every time. de Grey's `G` was never going to block, and now that is a
corollary rather than a separate computation.

It closes the Moser spindle's own field for good. `Q(zeta_3, sqrt-11)` has
degree 4, and **every** degree-2 and degree-4 type fails, so no unit-distance
graph over it can ever block — at any size, by any construction. The same for
`Q(zeta_3, sqrt-m)` at `m = 1, 2, 5, 6, 7, 10, 11, 13, 15`, each measured
separately and each failing.

And it agrees with every measurement here. `Q(zeta_7)`, `Q(zeta_9)` and
`Q(zeta_21)` all have `ord(5) = 6` with `-1` in the group it generates, so one
`sigma`-fixed prime of degree 6, residue degree 3 over `F` — predicted able to
block, and the 300 denominator-29 directions do. `Q(zeta_7)` is the **smallest
cyclotomic field that can block**: 3 and 4 give degree 2, 5 ramifies, 7 is
next. That is the same 7 that put 29 — the least prime splitting completely in
`Q(zeta_7)` — at the bottom of the blocking denominators, reached here from the
opposite direction entirely.

### A verdict of my own that was wrong

`cyclotomic_can_block(n)` used to return "cannot block" for **every** `n`
divisible by 5, on the grounds that 5 ramifies there. That confuses
ramification of 5 in `K/Q` with ramification of `K/F`, and they are different.
Writing `n = 5^a m` with `5` not dividing `m`, the inertia group at 5 is
`(Z/5^a)* x {1}` and conjugation is `(-1, -1)`, so

    K/F ramifies above 5  <=>  conjugation lies in inertia  <=>  m | 2,

that is, only for `n = 5^a` and `n = 2.5^a`. `Q(zeta_35)` has
`f = ord(5 mod 7) = 6` with the primes `sigma`-fixed, hence residue degree
**3** over `F` — and the blanket verdict called it unable to block. Corrected,
and the two ramified cases settled by exhaustion agree with the new logic:
`Q(zeta_15)` and `Q(zeta_20)` both have residue degree 1 over `F`.

One caveat is kept explicit. When `5 | n` the local ring is `O_p/p^e` rather
than a field, so the orbit classification — which is about residue fields —
only rules out the functionals factoring through `O/p`. A `True` there means
"not obstructed by the residue field", and the result carries a
`residue_field_only` flag saying so.

`cyclotomic_can_block(n)` returns the verdict from the arithmetic of 5, and
`orbit_can_block(kind, f)` decides an orbit by exhaustion. Two that fall out:
`Q(zeta_11)` blocks (`f = 5`, swapped), and therefore so does `Q(zeta_33)` —
which contains `zeta_3` for the triangles **and** `sqrt-11` for the Moser
rotation, in degree 20.

## The condition at 3, and the smallest field where both can hold

The condition at 5 says which fields can block. There is a second one, at 3,
that says which fields can carry the construction at all — and they pull in
opposite directions.

A rhombus `0, w, zeta_6 w, w(1 + zeta_6)` forces its tip to the apex's colour
at three colours, and `|1 + zeta_6| = sqrt3` whatever `w` is. Chain `k` of them
in directions `w_1, .., w_k`: every partial sum is forced to the origin's
colour, and the chain **closes** into a 4-chromatic graph when the last point
is also adjacent to the origin —

    | w_1 + .. + w_k |^2 = 1/3.

Now let `q` be a prime above 3 fixed by conjugation. Every unit step has
`v_q(u) + v_q(ubar) = v_q(1) = 0`, and `v_q(ubar) = v_q(u)` because `q` is
fixed, so `v_q(u) = 0`. A sum of such steps has `v_q >= 0`, while `1/3` has
`v_q = -e < 0`. Hence

> **Theorem.** If every prime above 3 is fixed by complex conjugation, no
> rhombus chain ever closes — at any length `k`, over any such field.

This generalises the earlier no-Eisenstein-spindle result from `k = 2` to every
`k`, and it *explains* the Moser spindle rather than merely permitting it:
`rho = (5 + sqrt-11)/6` has valuation `+1` at one prime above 3 of
`Q(sqrt-11)` and `-1` at its conjugate, which is possible only because 3
**splits** there. A chain needs some prime of `F` above 3 to split in `K`.

Stated for what it is: this closes the rhombus-chain mechanism — how the Moser
spindle and every spindle-type construction here works. It does not claim no
4-chromatic unit-distance graph exists over such a field by some other route.

### The two conditions together

| field | degree | residue deg at 5 | blocks | 3 splits |
|---|---|---|---|---|
| `Q(zeta_9)`, `Q(zeta_18)`, `Q(zeta_21)`, `Q(zeta_27)`, `Q(zeta_42)` | 6–18 | `>= 3` | yes | **no** |
| `Q(zeta_24)`, `Q(zeta_48)` | 8, 16 | 2, 4 | **no** | yes |
| **`Q(zeta_33)`** | **20** | **10** | **yes** | **yes** |

`Q(zeta_21)` blocks — one `sigma`-fixed prime above 5 of residue degree 6 —
but 3 is totally ramified there with a single prime, so nothing closes. The
first field where a chain construction and a blocked one can be **the same
object** is

> `Q(zeta_33) = Q(zeta_3, zeta_11)`, degree 20,

which carries `zeta_3` for the triangles and `sqrt-11` for the Moser rotation,
has residue degree 10 over `F` at 5, and has its two primes above 3 swapped by
conjugation. That the arithmetic picks out exactly the field containing both
the triangle root and the spindle rotation was not put in by hand.

## Building in `Q(zeta_33)`: what worked, and what did not

Two things were built in the field the arithmetic picked out, and both results
are worth having.

**Chains of three exist.** Over `Q(zeta_33)` the closing condition
`|1 + a + b|^2 = 1/3` — equivalently `Re(a) + Re(b) + Re(a.bbar) = -2/3` — has
solutions, and two of them give

    10 points, 19 edges, chi = 4

genuinely new 4-chromatic unit-distance graphs: three chained rhombi rather
than two paired ones, not a Moser spindle. The `k = 2` control returns exactly
the two rotations `(5 +- sqrt-11)/6`, as it must.

**And they still do not block.** Their 14 directions have module rank 4 — the
steps landed inside `Q(zeta_3, sqrt-11)`, the spindle's own field, which the
residue-degree theorem closes permanently. The graph is new; the arithmetic it
sits on is not. 964 of the 986 steps enumerated do lie outside that subfield,
so the narrowed search is not vacuous; it is running.

### Rotating about a shared point gives a bouquet

The 367-point union of the spindle with its 144 blocking rotations is
4-chromatic and blocked, and its 4-critical core is one spindle. The obvious
repair: delete a hitting set for the spindles, so no copy is 4-chromatic alone
and any surviving core must span copies.

**The hitting set has size one.** All 145 copies are rotations about the
origin, so they share exactly that vertex; delete it and the remaining 366
points are 3-colourable. The union was never an interlocking structure — it is
a bouquet of spindles tied at a knot, and the whole chromatic number lives at
the knot.

That says what any repair has to do: rotate about a point the copies do *not*
share, so they overlap in many vertices — which is exactly what de Grey does,
rotating `Y` about `(-2, 0)` rather than about one of its own vertices.

### Errors caught here, kept rather than edited away

Two enumeration faults, both of the kind that returns a clean zero and reads
like a theorem:

* the first `Q(zeta_33)` pass enumerated `a/abar` over a box of low powers of
  `zeta_33` and reported **no Moser spindle at all** — impossible, since
  `sqrt-11` lies in `Q(zeta_11)`. The Gauss sum
  `g = sum (k|11) zeta_11^k` needs `zeta_33^{3k}` up to `k = 10`, far outside
  that box. Fixed by constructing `g` directly and generating the unit steps
  *multiplicatively* — they form a group, so products of a few generators
  reach further than any box.
* the subfield filter returned "0 of 986 steps lie outside `Q(zeta_3,
  sqrt-11)`", because the membership test was written as a pivot check on a
  stacked matrix rather than the rank comparison it should have been. The
  correct test says 964 of 986.

## The three-rhombus chain, parametrised — and the field becomes a choice

The chain closes when `|1 + a + b|^2 = 1/3`. With `c = 1 + a`, `m0 = |c|^2 =
2 + r` and `r = a + abar`, the closing quadratic `cbar.b^2 - T.b + c = 0` has
`T = -2/3 - m0` and discriminant

    Delta = T^2 - 4 m0 = r^2 + (4/3) r - 8/9,

which depends **only on the real part of `a`**. Since `K = F(sqrt-3)`, that is
a square in `K` exactly when `3(8 - 12r - 9r^2)` is one in `F`; and `a` itself
exists as a unit step with `a + abar = r` exactly when `3(4 - r^2)` is. So the
whole question is a curve:

    y1^2 = 3(4 - r^2),      y2^2 = 3(8 - 12 r - 9 r^2).

The first conic carries the rational point `(r, y1) = (1, 3)`, so it is
rationally parametrised, and substituting collapses the pair to **one quartic**:

    r  = (m^2 - 6m - 3)/(m^2 + 3),        y1 = 3 + m(r - 1)
    V(m) = -39 m^4 + 540 m^3 - 666 m^2 - 324 m + 297,    y2 = sqrt(V)/(m^2+3)
    a  = (r + y1 sqrt-3 / 3)/2
    b  = (-8/3 - r + y2 sqrt-3 / 9) / (2(1 + abar))

Two conditions then come for free. `r + 2 = 3(m-1)^2/(m^2+3)` and
`2 - r = (m+3)^2/(m^2+3)` are both non-negative, so `|r| <= 2` at *every* real
embedding and the unit step `a` always exists. And a closing chain forces some
prime above 3 to be moved by conjugation — proved above — so **building** the
chain settles the condition at 3 instead of having to impose it. Hence

> **Every real `m` with `V(m) > 0` gives a chain of three rhombi in the plane,
> over the field `K = Q(m, sqrt(V(m)), sqrt-3)`.**

Checked numerically to machine precision and then exactly, in a degree-12
tower.

### The field stops being given and starts being chosen

Take `m` cubic. Then `F = Q(m, sqrt V)` is a totally real sextic, and the
residue degrees at 5 are read straight off the factorisation of
`prod_i (X^2 - V(m_i))` mod 5. Among the totally real cubics with `V` totally
positive, **40 give a field where every prime above 5 has residue degree at
least 3** — blocking-capable by the theorem above. Built over
`T^3 - 9T^2 + 14T + 8`, the chain is

    10 points, 16 edges, chi = 4, 20 directions, MODULE RANK 6

the first 4-chromatic graph here whose directions escape the spindle's rank-4
field. **The arithmetic no longer obstructs.** What does is the direction
count: 20 hyperplanes do not cover `PG(5,5)`.

### Why a longer chain does not help

The rhombus on `w` has edges `w`, `zeta_6 w`, and diagonal
`w(1 - zeta_6) = w.zeta_6bar`. So a step contributes exactly its
**`zeta_6`-orbit** — three projective directions — and splitting `w` into
`w.zeta_6 + w.zeta_6bar`, always possible since `zeta_6 + zeta_6bar = 1`,
stays inside that orbit. Measured: 20 directions at `k = 3`, and still 20 at
`k = 32` across 77 points and 161 edges. Length is free and buys nothing.

New directions need new **orbits** — which the chain does allow, because only
the closing sum is constrained and `w_1, .., w_{k-2}` are free.

### Errors caught in this stretch

* the pair sweep compared `(a+abar) + (b+bbar) + (a.bbar+abar.b)` against
  `-4/3`, but expanding `|1+a+b|^2 = 3 + 2[...]` makes the target `-8/3`. It
  was searching for `|1+a+b|^2 = 5/3`. The `k = 2` control it carried was
  right either way — `2 + (a+abar) = 1/3` really is `-5/3` — which is exactly
  why the fault survived. The parametrisation above has no target constant to
  get wrong.
* the cubic sweep used `3 * V(m)` where `V(m)` already carries the factor 3,
  so it searched `Q(sqrt(3V))` instead of `Q(sqrt V)` — different fields
  entirely. Caught by writing the derivation out numerically first.

## Blocking that carries weight: one chain, every edge load bearing

The field is chosen first. Over the degree-12 tower
`K = Q(m, sqrt V(m), sqrt-3)` with `m` a root of `T^3 - 9T^2 + 14T + 8`, every
prime of the real subfield above 5 has residue degree at least 3 — so the
residue-degree theorem does not close it — and measured directly, **the 450
directions of its 75 `zeta_6`-orbits block, at rank 12**. The material is there
before any graph is drawn. That ordering matters: blocking is monotone in the
direction set, so establishing that the field *can* supply a blocking set
comes before hunting for a graph that uses one.

Then the chain is grown into it. The move is to **replace a step `w` by three
unit steps summing to `w`**: any `u` leaves `z = w - u` to be split as
`v1 + v2`, which is a hash lookup once the pairwise sums of the enumerated
steps are tabulated. The total sum is untouched, so `|sum w_i|^2 = 1/3`
survives — asserted exactly at every round — so the closing edge survives and
`chi` stays 4, while each replacement brings new orbits into the direction set.

    round 22:  47 steps, 25 orbits, 150 directions, rank 12,  BLOCKS
    graph:     141 points, 236 edges, chi = 4, 152 directions, BLOCKED

### Why this one is different

| construction | blocked | what carried it |
|---|---|---|
| 107 points, `chi = 4` | yes | **pendants** — which change no chromatic number |
| 367 points, `chi = 4` | yes | every edge a spindle edge, but a hitting set for all 145 spindles has size **one**: a bouquet tied at a knot |
| **141 points, `chi = 4`** | **yes** | **one chain** — no copies to discard, no pendants to strip |

Every edge here is an edge of a rhombus. But the next sentence, that every
rhombus carries one link of the forcing, was a prediction — and it is wrong.

### Retraction: the core collapses here too

The 4-critical core of the 141-point graph is

    10 points, 16 edges, 20 directions, rank 6 — and it does NOT block,

which is a three-rhombus chain: the profile the `k = 3` chain had before any
growth. The long chain is not minimal, and the blocking is still not load
bearing in the strict sense. The claim is withdrawn.

The reason is visible once looked for. Every partial sum
`B_j = (1 + zeta_6)(w_1 + .. + w_j)` is forced to the origin's colour, so if
**any** two of them land at distance 1, that pair already contradicts a
3-colouring and a shorter chain closes inside the long one. With 47 steps
there are over a thousand such pairs, and some hit. Greedy deletion keeps the
short one and discards the rest — the same collapse the bouquet showed,
reached by a different route.

The repair is a condition imposed during growth rather than hoped for: accept
a replacement only when no pair `(B_i, B_j)` other than the closing
`(B_0, B_k)` sits at distance 1. With that guard the chain grows through 5, 7,
9 steps at ranks 8, 10, 12 with no premature closing.

Recorded because a prediction about a critical core has now failed twice here,
in two different constructions. They are not worth making.

## The gate, strengthened: every finite abelian quotient

A coset colouring is the bottom rung of something much larger. For **any**
finite abelian `G` and homomorphism `phi` from the edge module `M` to `G` with
`0` not in `phi(D)`, colour `v` by the colour of `phi(v - v0)` in a proper
colouring of the Cayley graph `Cay(G, phi(D))`. Adjacent vertices differ by an
element of `D`, `phi` sends it to a nonzero connection element, so their
colours differ:

    chi(Gamma) <= chi(Cay(G, phi(D)))     for every such phi

> **Every 6-chromatic unit-distance graph has Cayley chromatic number at least
> 6 in every finite abelian quotient.**

Blocking is the case `G = Z/5`: there `phi(D)` missing `0` makes the Cayley
graph the complete graph `K_5`, whose chromatic number is exactly 5, so *any*
valid `phi` settles it. That is why "no `phi` to `Z/5`" was the right
condition — and why it is only the first of a family. Above 5 the Cayley graph
is no longer complete and its chromatic number has to be computed, so the
screen keeps biting after blocking stops.

`periodic_screen(vecs, n)` runs it by CEGAR: solve for a `phi`, colour its
Cayley graph, and if that needs more than five colours, exclude this `phi` and
solve again. `exhausted` with no `phi` at all is exactly blocking, for that
`n`. A hit at any modulus proves the graph 5-colourable outright, and no
amount of blocking at 5 can save it.

Run on the 300 denominator-29 directions, which block at 5:

| modulus | verdict |
|---|---|
| 5 | no homomorphism at all — blocking |
| 6 | **exhausted**: all 48 homomorphisms need more than 5 colours |
| 7 … 20 | 60 homomorphisms tried at each, every one needing more than 5 |

So the set survives the stronger gate at every modulus from 5 to 20. That is
worth more than blocking alone: it is the condition an actual 6-chromatic
candidate would have to meet, and it is checkable one modulus at a time.

## Why every known construction stops at five

A rotation `rho` has `|rho| = 1`, so `rho.rhobar = 1`, and its chord is
`|1 - rho|^2 = 2 - (rho + rhobar)`. Hence

    the chord is rational  <=>  rho + rhobar is rational
                           <=>  rho is a root of X^2 - (2-c)X + 1
                           <=>  [Q(rho) : Q] <= 2.

**A rotation with rational chord lives in a quadratic field.** Compose several
and the field generated is a compositum of quadratic fields — multiquadratic —
whose Galois group is elementary abelian. Every decomposition group at 5 is
then elementary abelian with cyclic quotient by inertia, so the residue degree
is at most 2, below the bound; and if `K/F` happens to ramify above 5, the
collapse of `N` to `{+1,-1}` settles it instead. Either way:

> **A multiquadratic unit-distance graph has a coset 5-colouring, so its
> chromatic number is at most 5.**

And **every rotation in de Grey's construction has a rational chord** —
computed from the angles, not read off the paper:

| rotation | `\|1 - rho\|^2` | field |
|---|---|---|
| hexagonal, 60° | `1` | `Q(sqrt-3)` |
| Moser, `2 arcsin(1/(2 sqrt3))` | `1/3` | `Q(sqrt-11)` |
| `Sb`, `2 arcsin(1/4)` | `1/4` | `Q(sqrt-15)` |
| `Ya`, `pi/2 + arcsin(1/8)` | `9/4` | `Q(sqrt-7)` |
| `Yb`, `pi/2 - arcsin(1/8)` | `7/4` | `Q(sqrt-7)` |

whose compositum is `Q(sqrt-3, sqrt-11, sqrt-15, sqrt-7)` — exactly the
`Q(sqrt3, sqrt5, sqrt7, sqrt11)` the paper names, since
`sqrt-15 = sqrt-3 . sqrt5`. The field was not assumed; it falls out of the
five chords.

> **Corollary. A 6-chromatic unit-distance graph must use a rotation whose
> chord is irrational.**

> **Corrected later**, in "Exoo–Ismailescu rebuilt, and the denominator that
> the project filtered out": the residue-degree theorem behind both statements
> needs edge vectors integral at 5, which this summary dropped. An edge vector
> with 5 in its denominator can block every coset 5-colouring, so neither the
> claim nor the corollary holds as written.

That is the whole explanation of the barrier at five. Rational chords are what
one naturally reaches for — they are the rotations carrying a lattice point to
another at a rational distance — and each buys exactly one square root. No
amount of ingenuity inside that habit can pass five, because the obstruction
is arithmetic and is fixed the moment the rotations are chosen.

It also says what the chain construction above is for, and that it delivers.
The chain's rotation has `a + abar = r = (m^2 - 6m - 3)/(m^2 + 3)` with `m` a
root of `T^3 - 9T^2 + 14T + 8`, so its chord is

    2 - r = (919 + 222 m - 36 m^2)/397,    of degree 3 over Q.

**Irrational** — the first construction here meeting the condition the
corollary demands of any 6-chromatic candidate.

## A 4-critical blocked unit-distance graph

The chain closed into a **necklace** is, as a graph, a cycle of `k` diamonds —
each rhombus `B_{j-1}, M_j, M'_j, B_j` is `K_4` minus the edge
`B_{j-1}B_j`, five edges — plus the closing edge `B_k B_0`. So it has

    3k + 1 points and 5k + 1 edges, and nothing else,

provided no two of its points accidentally land at distance 1. That proviso is
checkable by counting, and the 47-step necklace meets it exactly: **142 points,
236 edges**, and `5·47 + 1 = 236`. Every rhombus edge is forced to be present
by construction, so a total of `5k+1` leaves room for no others.

Then 4-criticality is a **proof**, not a prediction — which matters, since a
prediction about a critical core has failed twice here.

* `chi >= 4`: in each diamond `B_{j-1}, M_j, M'_j` is a triangle and `B_j` is
  adjacent to both middles, so `c(B_j) = c(B_{j-1})`. All tips share a colour,
  and `B_k` is adjacent to `B_0`.
* Remove a middle `M_j`: its diamond becomes the path `B_{j-1} M'_j B_j` and
  stops forcing. Colour the tips before `j` with 0, those from `j` on with 1,
  `M'_j` the third colour, and each intact diamond's middles the two colours
  its tips leave. `B_k = 1` differs from `B_0 = 0`. Proper.
* Remove a tip `B_j`: the two diamonds meeting there become triangles, the two
  runs of tips colour independently, and the same assignment works. Removing
  `B_0` deletes the closing edge outright.

**Every vertex is critical.** Verified combinatorially for `k = 3, 4, 5, 7`,
vertex by vertex, with the geometry stripped out.

> **A closed rhombus necklace whose step orbits block is a 4-critical blocked
> unit-distance graph.**

And the 47-step necklace over the degree-12 tower — grown with the
premature-closing guard, so no shorter necklace sits inside it — reaches 25
orbits and 150 directions, and **those block**.

**Confirmed by machine, independently of the proof.** Greedy deletion over all
142 vertices could remove none of them:

    4-CRITICAL CORE: 142 points, 236 edges, 152 directions, rank 12, BLOCKED

The core is the whole graph. Unlike the two earlier predictions about critical
cores — both of which failed — this one was a proof before it was a
measurement.

That is blocking which cannot be separated from the chromatic number. Not
pendants, which change nothing. Not a bouquet, where one vertex carried
everything. A graph in which deleting **any** vertex drops it to 3-colourable,
and whose direction set admits no coset 5-colouring at all.

A shorter one exists too: 43 steps, 23 orbits, 138 directions, also blocking —
130 points.

### And the stronger gate bites, on this very object

The necklace's directions block at 5, and survive `n = 6` and `n = 7`. At
`n = 8` they do not:

| modulus | verdict |
|---|---|
| 5 | no homomorphism at all — blocking |
| 6 | 60 homomorphisms tried, all needing more than 5 |
| 7 | no homomorphism at all — blocking |
| **8** | **5-colourable**: the seventh homomorphism has Cayley chromatic number **4** |

So colouring `v` by that colouring of `phi(v - v0)` is a proper 5-colouring of
*any* graph over those directions. **The necklace can never be the substrate
of a 6-chromatic graph**, however blocked and however critical it is.

### What that failure actually was

Diagnosed rather than left as a curiosity. The failing homomorphism sends the
directions onto `S = {1,2,3,5,6,7}` — everything but **4** — and
`Cay(Z/8, S)` has chromatic number 4, because `{0,4},{1,5},{2,6},{3,7}` are
independent pairs. Missing any element other than 4 leaves `chi = 8`.

And `{0, 4}` is a **subgroup** of `Z/8`. Avoiding it is the same as a
homomorphism to `Z/8 / {0,4} = Z/4` nonzero on every direction — a coset
colouring with **four** colours. So the `n = 8` result was no subtlety at all:
it said the necklace is 4-colourable, which it is.

That sharpens the screen and makes it *cheaper*. A coset colouring mod `n`
gives `chi <= n`, so

> **A 6-chromatic unit-distance graph must block at `n = 2, 3, 4` and `5`.**

Four SAT calls, no Cayley chromatic numbers. Measured:

| direction set | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| necklace, 138 | blocks | blocks | **coset colouring** | blocks |
| denominator-29, 300 | blocks | blocks | blocks | blocks |
| the field's 450 | blocks | blocks | blocks | blocks |

So the necklace's gap is **not forced** — the field has the material, and a
longer necklace can reach it. That is what the growth now targets.

And the target is cheap. Running the CEGAR cover over all four moduli at once
— hold a set of orbits, ask `has_homomorphism` at each `n` for a `phi` it
misses, add the orbit killing the most escapes collected so far — the loop
closes at

    26 orbits, 156 directions, blocking at 2, 3, 4 and 5

against the 25 that `n = 5` alone needed. The four conditions together cost
almost nothing over the one.

> **Corrected below.** Every "blocking at 2, 3, 4 and 5" in this section and
> the next was read off a search over `Z^d` rather than over the module the
> directions generate — see *A flaw in the blocking test*. On the right module
> `n = 4` falls away; `n = 5`, the gate, survives, and `n = 2, 3` were free
> all along for a 4-chromatic graph.

## A field with de Grey's spindle *and* the arithmetic a sixth colour needs

A distance `d` spindles iff `K` holds a rotation with `|1 - rho|^2 = 1/d^2`.
With `t = rho + rhobar = 2 - 1/d^2` one gets `4 - t^2 = (4d^2 - 1)/d^4`, so
since `K = F(sqrt-3)` the condition is

> a distance `d` spindles **iff `3(4d^2 - 1)` is a square in `F`**.

At `d^2 = 3` — de Grey's distance, the rhombus tip — that is **33**. And
`F = Q(m)(sqrt V)` contains `Q(sqrt33)` exactly when `V = 33 ·` (a square in
`Q(m)`): if `sqrt V` lay in `Q(m, sqrt D)` then `V = a^2 + b^2 D + 2ab sqrt D`
forces `ab = 0`, and `b = 0` would make `V` a square outright.

**33 is positive**, so `V = 33 s^2` is compatible with `V` totally positive,
which the chain needs. Searching the totally real cubics with `V` totally
positive, filtered by the necessary condition that `N(V)/33^3` be a rational
square, turns up two — and one of them is the object:

    x^3 - 10x^2 + 26x - 11        totally real, irreducible, 5 INERT
    V(m) = 1947 - 4653 m + 1848 m^2          totally positive
    V = 33 s^2   with   s = 13 - 26 m + 5 m^2        checked exactly

So `F = Q(m, sqrt33)` and `K = F(sqrt-3) = Q(m, sqrt-3, sqrt-11)`, degree 12,
which holds **the Moser rotation `(5 + sqrt-11)/6`**. And 5 is inert in `Q(m)`
— the cubic has no root mod 5 — and inert in `Q(sqrt33)`, since `33 = 3` mod 5
is a non-residue; so its residue degree in `F` is `lcm(3,2) = 6`, and `K/F` is
unramified there because `-3` is a unit at 5. **Both conditions of the
residue-degree theorem hold.**

> **The first field carrying both the rotation that takes four colours to five
> and the arithmetic that a sixth requires.**

Stated for what it is: this is where a 6-chromatic graph *could* live, not one
that does. And de Grey's **other** rotations are not available here — chord
`1/4` needs `sqrt-15`, hence `sqrt5`, and `F = Q(m)·Q(sqrt33)` has `Q(sqrt33)`
as its only quadratic subfield because `Q(m)` is cubic. His construction
cannot be transplanted whole. Only the final spindling step is available; the
4-chromatic forcing structure beneath it would have to be rebuilt from the
rotations this field *does* have, namely those with `3(4d^2 - 1)` in `(Q*)^2`
or in `33(Q*)^2`.

## Why four-colour forcing needs distance, not a gadget

The rhombus forces at three colours because the triangle `B, M, M'` uses all
three, so `B'` — adjacent to `M` and `M'` — has only `B`'s colour left. The
analogue at four would need a vertex whose neighbourhood uses three colours in
every 4-colouring. **It does not exist locally**, and the reason is short.

A triangle inside `N(v)` would make `{v} u T` a `K_4`, which no unit-distance
graph in the plane contains. More: `N(v)` lies on the unit circle about `v`,
where two points are adjacent exactly when they are 60° apart — so each has at
most two neighbours there, and **every cycle is a full hexagon**, of even
length. Hence

> **The neighbourhood of any vertex of a unit-distance graph is bipartite.**

So it is 2-colourable, and at four colours `v` always keeps at least two
choices. No vertex's colour is ever forced by its neighbourhood alone.

Measured on the necklace, which makes the point concretely: **0 of its 8385
non-adjacent pairs are monochromatic in every 4-colouring**. Each diamond
gives its tip two choices at four colours and nothing downstream closes them.
The necklace cannot be spindled to five.

This is why de Grey's graph is 1581 vertices and not 10. Four-colour forcing
has to be assembled out of long-range structure; it cannot be bought with a
local gadget the way the rhombus buys it at three.

## A 4-critical graph blocking at every modulus up to five

The first necklace blocked at 5 and failed at 4 — which is what its apparent
`n = 8` Cayley failure had been saying all along. Aimed at the 26-orbit cover
that blocks at all four, the growth closes one orbit further out:

    51 steps, 27 orbits, 162 directions, blocking at 2, 3, 4 and 5
    graph:  154 points, 256 edges  =  3·51+1 and 5·51+1, exactly
    chi = 4, 164 directions, BLOCKED
    4-critical core: the whole graph, 154 points, still BLOCKED

The counts matching `3k+1` and `5k+1` **exactly** is the hypothesis of the
necklace theorem — no two points accidentally at distance 1 — so
4-criticality is proved, and greedy deletion confirms it by removing nothing.

> **A 4-critical unit-distance graph whose directions admit no coset colouring
> with 2, 3, 4 or 5 colours.**

> **Corrected below.** Same flaw, same outcome: on the module the verdict is
> `2, 3, 5`. And of those four, only `n = 4` and `n = 5` were ever content —
> a 4-chromatic graph blocks at 2 and 3 for nothing, since a coset colouring
> mod `n` is a proper `n`-colouring. So what this graph really carries is the
> gate, and the `n = 4` claim is withdrawn.

And the Cayley screen, which caught the previous necklace at `n = 8`, now
passes there and at **every modulus from 5 to 20** — no homomorphism at all at
5, and at each of the other fifteen, sixty homomorphisms tried and every one
needing more than five colours.

Every necessary condition this work has produced, met at once, by a graph that
is critical rather than padded.

What it is **not** is 6-chromatic. It is 4-chromatic, and it cannot be
spindled upward: by the bipartite-neighbourhood theorem no vertex's colour is
ever forced by its neighbourhood at four colours, so the rhombus trick that
carried 3 to 4 has no analogue here. That is the honest shape of the gap.

## Four-colour forcing, extracted — and the same question at five

A single pair forced monochromatic in every 4-colouring is too much to hope
for: the necklace has none of its 8385, and forcing is never local. What works
is weaker and **disjunctive**. For a vertex `u`, say `(*)` holds at `u` when

> every 4-colouring puts `u`'s colour somewhere on `u`'s `sqrt3`-sphere.

One SAT call: fix `c(u) = 0`, forbid colour 0 on the whole sphere, and UNSAT
is the property. Measured:

| graph | points | vertices with `(*)` |
|---|---|---|
| `Sa` | 397 | **none** |
| `Y` | 791 | **the origin** only, on a sphere of 12 |

A full survey of all 791 vertices of `Y` finds **exactly one**: the shared
centre of the two copies. de Grey's forcing lives at a single point.

So the forcing appears exactly where de Grey puts it — in `Y = Sa u Sb`, not
in `Sa` alone — and the jump from 397 to 791 points is what buys it.

And `sqrt3` is forced to be the distance: `|1 - rho|^2 = 1/3` means the
rotation angle has `cos = 5/6`, so a point at `sqrt3` moves to distance
`sqrt3 · (1/sqrt3) = 1` — adjacent. The Moser rotation spindles this sphere
and no other.

### The same question one colour up

That is the shot at six, so it was asked directly of the only 5-chromatic
graph there is:

> is there a vertex `u` of `G` such that **every 5-colouring** puts `u`'s
> colour somewhere on `u`'s `sqrt3`-sphere?

**No** — not at one of `G`'s 1581 vertices. And since `sqrt3` was only forced
at four colours by the rotation that spindles it, the sweep was widened to the
**60 commonest squared distances** in `G`, each tested at every centre with a
sphere of four or more points — spheres up to 12, over a thousand centres per
distance:

    0 hits.

> **de Grey's `G` does not force at five colours on any common sphere.**

Consistent rather than surprising: `G` is 5-chromatic, so its 5-colourings are
plentiful where `Y`'s 4-colourings are tight. The step that bought forcing at
four was `Sa` to `Y`, 397 points to 791. The analogue at five has to be taken
above 1581 — and that is the honest frontier.

## de Grey's last step is one forced pair, and his field is his chain

Read `G = Ya u Yb` backwards. It is two copies of `Y` turned about
`p = (-2, 0)` by `pi/2 +- arcsin(1/8)`; the angle between the copies is
`2 arcsin(1/8)`, so a point at distance 4 from `p` has its two images exactly
one apart. For that to be a contradiction rather than a case split, `Y` has to
supply not a sphere condition but a **pair**:

> `p` and `q` at distance `d`, monochromatic in every proper 4-colouring.

Given one, the rest is a line. Let `rho` be a rotation about `p` with
`|rho| = 1` and `|1 - rho| = 1/d`, so `|q - rho(q)| = d.(1/d) = 1`. In
`H u rho_p(H)` both copies read `c(q) = c(p)`, because `rho` fixes `p` and
carries `H` onto a copy of itself — but `q` and `rho(q)` are adjacent.

> **Theorem.** If `H` carries a pair at distance `d` monochromatic in every
> proper `k`-colouring, and the field admits a rotation closing `d`, then
> `H u rho_p(H)` is `(k+1)`-chromatic.

That lemma is not new here — it is `hn/spindle.py`, stated in its docstring
and automated by `ForcedPairFinder`, from earlier in this work. What is new is
reading de Grey's own last step through it: *which* pair, *how many* edges the
union adds, and the arithmetic of which distances a field can close.

The edge counts say this is exactly what `G` is. `Y` has 791 vertices and 3938
edges; `G` has `1581 = 2.791 - 1` and `7877 = 2.3938 + 1`. **The union adds one
edge.** That edge is the whole step from four colours to five.

And the pair is there. Scanning `Y`'s six distance-4 pairs, exactly one is
monochromatic in every 4-colouring — `(2,0)` and `(-2,0)` — and the solver has
to work for it, 282 seconds of unsatisfiability proof against milliseconds for
the five that are not forced. `(-2,0)` is de Grey's pivot.

### Which distances a field can close

Pure arithmetic. With `D = d^2` the rotation satisfies
`rho + rhobar = 2 - 1/D` and `rho.rhobar = 1`, so it is a root of
`t^2 - (2 - 1/D)t + 1`, of discriminant `-(4D - 1)/D^2`. In real coordinates
that is `cos = 1 - 1/(2D)`, rational always, and

    sin = sqrt(4D - 1) / (2D),

so the only question is whether `sqrt(4D - 1)` lies in the field, with
`D >= 1/4` forced since `2d sin(theta/2) = 1` is unachievable below it. Now run
de Grey's own chain of distances through it:

| step | what it is | `D` | `4D - 1` | radicand |
|---|---|---|---|---|
| 1 | the triangular lattice | 1 | 3 | **3** |
| 2 | the Moser spindle | 3 | 11 | **11** |
| 3 | `Sb = rho(Sa)`, `sin = sqrt15/8` | 4 | 15 | **15** |
| 4 | `Ya u Yb`, `sin = 3 sqrt7 / 8` | 16 | 63 | **7** |

`Q(sqrt3, sqrt5, sqrt7, sqrt11)` — his field, in the order he introduces it.
**His field is not a choice. It is what his chain demands, term by term.**

### The chain doubles, and it stops where the field stops

`Y`'s forced pair is not anywhere: `(2,0)` and `(-2,0)` both sit on the ring of
radius `sqrt(D) = 2` about the union's pivot, antipodally, so at squared
distance `4D`. That is where the rigidity is — the ring is exactly the set the
rotation moves by one. So the chain doubles, `D -> 4D`, and the step from `D`
needs `sqrt(16D - 1)`:

| `D` | 1 | 4 | 16 | 64 | 256 |
|---|---|---|---|---|---|
| `16D - 1` | 15 | 63 | 255 | 1023 | 4095 |
| radicand | 15 | 7 | **255 = 3.5.17** | 1023 | 455 |

de Grey has `3, 5, 7, 11`, so he closes 1, 4 and 16 and stops: 255 asks for
`sqrt17`, which he has not got. **His construction is exactly as long as his
field allows.** Adjoining `sqrt17` reopens it — `closable_distance(64, (3,5,7,11,17))`
is true.

### What this buys, and what it does not

Two things, immediately. First a pruning: the forced pair lives on the ring,
so a union is scanned in sixty pairs instead of eighty thousand. Second a
statement of what is missing at five colours, which can now be measured rather
than guessed.

Measured, with the pair test (fixing `c(a) = 0` is free, colours being
interchangeable, so each query is one pair of assumptions against a single
incremental solver, and unsatisfiable means forced):

| graph | | pairs at a closable distance | forced |
|---|---|---|---|
| `Sa`, over `K` | 397 pts, 1974 edges | 4200 | none |
| `X`, the Moser closure over `K` | 597 pts, 1476 edges | 1762 | none |
| `Y`, de Grey's | 791 pts, 3938 edges | 6 at distance 4 | **one** |
| `G`, de Grey's, at **five** colours | 1581 pts, 7877 edges | 21358 | none |

At four colours the pattern is de Grey's own: neither seed forces, the union
does. At five colours `G` carries nothing, and not narrowly — every one of the
21358 queries came back satisfiable inside a 40000-conflict budget, and not one
needed the budget. **A sixth colour is not one rotation away from `G`.**

### What `K` can and cannot close

`K = Q(m, sqrt-3, sqrt-11)` is not of the form `F(i)`, and the difference
bites. A rational `r` has `sqrt(r)` in `K` only through one of `K`'s three
quadratic subfields `Q(sqrt-3)`, `Q(sqrt-11)`, `Q(sqrt33)` — the cubic `Q(m)`
admits none, 2 not dividing 3 — so `D` is closable over `K` exactly when the
squarefree part of `1 - 4D` is `-3` or `-11`. Integer `D` up to 139:

    1, 3, 7, 19, 25, 37, 61, 69, 91, 127, 135

`K` keeps de Grey's first two steps and **loses both of the last two**: 4 needs
`sqrt-15`, 16 needs `sqrt-7`, and `K` has neither. What it offers instead is
`1 -> 3 -> 7`, and the Moser closure over `K` realises `D = 1/3, 1, 3` and `7`
— 588 pairs at `sqrt7`. So the port of de Grey's architecture to the one field
that blocks at every modulus up to five is not a translation. It is a different
chain, and finding its forced pair is the open end of this work.

### The doubling step is almost nowhere over `K`

Where `Y`'s forced pair sits is not incidental: `(2,0)` and `(-2,0)` are
antipodal on the ring the rotation moves by one. That is an observed
mechanism, not a theorem — nothing forbids a forced pair off the ring — but it
is *reproducible*. Rerunning de Grey's own step under the ring pruning, with
no knowledge of his answer, turns up exactly one forced pair in
`Sa u rho_4(Sa)`, at `d^2 = 16 = 4D`, after 239 seconds of unsatisfiability
proof. The pruning recovers his construction from scratch.

If that is the mechanism, then asking which `D` admit the step — `D` and `4D`
both closable — separates the two fields sharply. Over `Q(sqrt3, sqrt5, sqrt7,
sqrt11)` they are common:

    1/2, 1, 4, 17/2, 37/4, 61/4, 86, 397/4, 721/4, 271, ...

and de Grey walks two in a row, `1 -> 4 -> 16`, stopping because 16 is not on
the list. Over `K`, searched to `D = 40000`, there are **two**: `7/12` and
`397/4` — and neither chains again (`7/3 -> 28/3` needs `sqrt327`;
`397 -> 1588` needs `sqrt6351 = sqrt(3.29.73)`).

The reason is a congruence. If `4D - 1 = 3u^2` then `16D - 1 = 3(4u^2 + 1)`,
and `3(4u^2+1) = 11v^2` forces `u^2 = 8 mod 11`, a non-residue, while
`4u^2 + 1 = w^2` has only `u = 0`. If `4D - 1 = 11u^2` then
`16D - 1 = 44u^2 + 3`, never `11v^2`, and `3v^2` only along the Pell equation
`v^2 - 132 u^2 = 1`, whose fundamental solution `23^2 - 132.2^2 = 1` gives
`D = 397/4` and whose next solution is far out of reach of any unit-distance
graph.

So the field that blocks at every modulus up to five is precisely the field
where de Grey's mechanism has almost nowhere to stand. That is not a defeat —
it is the sharpest statement yet of why the two halves of this problem resist
being solved at once, and it says exactly what a construction over `K` must
do instead: find its forced pair off the ring.

## A flaw in the blocking test, an audit, and one withdrawn claim

A coset colouring is a homomorphism `phi` from the group the points generate
to `Z/n`; it is proper exactly when `phi` is nonzero on every edge vector, and
blocking is the assertion that no such `phi` exists. The group that decides it
is `M`, the subgroup the edge vectors generate. `has_homomorphism` was
searching over `Z^d` — the ambient lattice of whatever coordinates the vectors
happened to be written in.

Those are different questions, and the difference points the wrong way. `M`
sits inside `Z^d`, possibly properly, and `Z/n` is not injective, so a
homomorphism `M -> Z/n` need not extend to `Z^d`. The search therefore finds
*too few* functionals and can report blocking that is not there. One dimension
is enough to see it:

    d = 1, D = {2}, n = 2.  Over M = 2Z the map phi(2) = 1 escapes.
    Over Z every psi has psi(2) = 0, and the test says "blocked".

Dividing out the global content kills that example, which is why the pipeline
has done it from the start — but content 1 does not give `M = Z^d`.

### When the two tests can disagree, decided without SAT

`M` sits in its saturation with finite quotient `T`, and restriction
`Hom(Z^d, Z/n) -> Hom(M, Z/n)` is onto exactly when `Ext^1(T, Z/n) = T/nT`
vanishes — when no invariant factor of `M` shares a prime with `n`. An
invariant factor is divisible by `p` exactly when the rank of the direction
matrix drops mod `p`. So

> the two tests agree at `n` **iff** `rank_p = rank_Q` for every prime `p | n`,

two Gaussian eliminations and no solver. And only one direction of a verdict
was ever at risk: *"does not block"* exhibits a `phi`, and a `phi` on `Z^d`
restricts to `M`, so **every escape ever found is genuine**. Only blocking
claims needed rechecking.

### The audit

| object | | over `Z^d` | over `M` | |
|---|---|---|---|---|
| denominator-29 set | 300 vectors, index 1 in `Z^12` | 2,3,4,5 | 2,3,4,5 | unchanged |
| de Grey's `G` | 133 vectors, rank 16 of 32 | 2,3,4 | 2,3,4 | unchanged |
| `U = G u w.G` | via a rotated denominator-29 subset | 2,3,4,5 | 2,3,4,5 | unchanged |
| the 133-point 4-critical necklace | 140 directions, rank 12 | 2,3,4,5 | **2,3,5** | **corrected** |
| `G u rho(G)` over `Q(m)(sqrt3,5,7,11)` | 268 directions, rank 32 | 2,3,4,5 | **2,3,4** | **withdrawn** |

`U`'s blocking survives because monotonicity survives the module version: if
`S` is inside `D` then every `phi` on `<D>` restricts to `<S>`, so a blocked
subset blocks the whole set. Its blocking comes from a rotated copy of the
denominator-29 set, which is saturated, so nothing moved.

The last row is the one that exposed the flaw. It was about to be reported as
a second 5-chromatic graph blocking at every modulus up to five, got cheaply
by bolting a rotated copy of de Grey's graph onto itself over a field where 5
has residue degree 3 — `m` a root of `x^3 - 10x^2 + 26x - 11`, irreducible mod
5. The chromatic number is untouched (the two copies share one vertex, and
`1581 = 2.791 - 1` all over again), and over `Z^32` the directions blocked at
five. Over their own lattice they do not. **The claim is withdrawn.**

### The gate verdict was never at risk

The rank test says so without any Hermite reduction. The necklace's 140
directions have rank 12 over `Q` and

    rank mod 5 = 12,   rank mod 3 = 4,   rank mod 2 = 2.

Full rank mod 5 means `M` is 5-saturated, so restriction
`Hom(Z^12, Z/5) -> Hom(M, Z/5)` is onto and the two tests agree at `n = 5`
**by theorem**. The collapse to rank 2 mod 2 and rank 4 mod 3 is exactly where
the ambient test was saying nothing — and `n = 4` is where the verdict moved.

### What survives

The gate is `n = 5`, and everything that mattered there stands. `U` still
meets the sharpened gate in full. The necklace still blocks at the gate, and
at 2 and 3 — what it loses is `n = 4`, so it no longer meets the sharpened
gate in full. For a 4-chromatic graph, admitting a coset colouring mod 4 is
what one should expect; the interesting thing was always `n = 5`.

## What a forced pair actually is, and how far five is from six

`H` carries a pair `a, b` monochromatic in every proper `k`-colouring exactly
when `H` plus the single edge `ab` has no proper `k`-colouring. Same sentence
twice, and the second reading is the useful one:

> **A forced pair is one extra edge that pushes `chi` from `k` to `k+1`.**

The spindle turns that virtual edge into geometry. If the field closes
`|a - b|` then `rho` about `a` sends `b` to distance exactly 1 from itself,
both copies of `H` in `H u rho_a(H)` read `c(b) = c(a)`, and the virtual edge
is a real one. So the whole of *get from `k` colours to `k+1`* is:

> find a `k`-chromatic unit-distance graph that becomes `(k+1)`-chromatic when
> **one** edge is added, at a distance the field can close.

At `k = 3` that graph is the unit rhombus and the edge joins its two tips at
`sqrt3` — `4D - 1 = 11`, and the closing rotation `(5 + sqrt-11)/6` is Moser's.
At `k = 4` it is `Y` and the edge joins `(2,0)` to `(-2,0)` at 4 — `4D-1 = 63`.
At `k = 5` nothing of the sort is known, and this says how far off it is:
**`G` is 5-chromatic, and adding any one of its 21358 pairs at a closable
distance leaves it 5-colourable**, with no query even reaching a
40000-conflict budget.

### Density is not obtained by closing under rotations

`S` works as a seed because it is 39 points in a small region whose twelve
images overlap heavily — 397, not 468. Doing the same to `G`:

    W = G closed under the 12-element dihedral group
    18966 points out of 12 x 1581 = 18972, so six shared and nothing else
    94548 edges, mean degree 10.0 -- G's own 10.0
    0 forced pairs at five colours among the 400 busiest vertices

`G` spans too much for its own rotations to interlock. **The move that builds
the fourth floor does not build the fifth.**

## Most of the sharpened gate is free — and one of my own claims is a tautology

A coset colouring mod `n` **is** a proper `n`-colouring. So if one exists then
`chi <= n`, and contrapositively

> `chi(Gamma) > n`  implies  `Gamma` blocks at `n`,

with no arithmetic involved at all. Two consequences, and the first is against
this work's own framing.

**The sharpened gate is a tautology.** "Every 6-chromatic unit-distance graph
blocks at `n = 2, 3, 4, 5`" is true because such a graph has no proper
`n`-colouring for any `n <= 5`, so it certainly has no coset one. As a
necessary condition on the target it says nothing that `chi >= 6` does not
already say. Measured on `G`, which is 5-chromatic:

    blocks at 2, 3, 4  -- every modulus below its chromatic number, free
    fails at 5         -- the barrier theorem, the one place content existed
    blocks at 6        -- content of a different kind

**What survives is the reading as a design criterion**, and there it is sharp.
For a graph of chromatic number `c`, blocking at `n < c` is free and blocking
at `n >= c` is real. So of the necklace's four moduli:

    chi = 4:   n = 2, 3 free;   n = 4 and n = 5 are the content.

The corrected verdict `[2, 3, 5]` therefore says the necklace **keeps the
gate** — which is the thing a sixth colour needs — and loses the one other
real fact it had. The headline "blocks at every modulus up to five" was, for a
4-chromatic graph, two free facts and two real ones, and one of the real ones
went.

## The anatomy of `Y`: one shared point and six edges

Measured, not inferred. `Sa` and `Sb = rho_4(Sa)` have 397 points each and
their intersection is **a single point, the origin**; the union is 793, and
`Y` is that less the two vertices de Grey drops. The edges decompose exactly:

    2 x 1974 = 3948   the two copies
          + 6         edges joining the exclusive half of Sa to that of Sb
         - 16         taken away with the two dropped vertices
        = 3938

So `Y` is two copies of `Sa` glued at one point by six edges — and that is the
entire difference between a graph with no forced pair and one that has one.
`Sa` alone: 4200 pairs at a closable distance, **none forced**. `Y`: the pair
`(2,0), (-2,0)`, which lies **wholly inside the `Sa` copy**. Six edges landing
elsewhere are what make two points of `Sa` unable to differ.

That is a sharp and cheap filter for the same search over another field. A
rotation about the origin producing no cross edge glues two lumps at a point
and can force nothing new, so only the ones that *bite* deserve a pair scan.
Sweeping the 3030 units of `K = Q(m, sqrt-3, sqrt-11)` as rotations of `Sa`
finds them in quantity, and harder than his:

> **one shared point and thirty cross edges**, against his six.

## Solving for the rotations that bite, instead of sampling for them

Sampling finds none. All 3030 known units of `K`, used as rotations of `Sa`,
leave `Sa` and its image sharing only the origin with **zero** cross edges
once the float filter is checked exactly — the counts a `1e-9` tolerance
reported were artefacts of evaluating long elements of `K` in double
precision. Nor should sampling work: a cross edge is an exact algebraic
condition, and de Grey did not stumble on `2 arcsin(1/4)` either.

Set it up properly. A cross edge is `p, q` in `Sa` with `|p - u.q| = 1` and
`|u| = 1`. Put `w = u.q`, `A = |q|^2`, `P = |p|^2`; then `|w|^2 = A` and
`|w - p|^2 = 1` expand to

    w.pbar + wbar.p = A + P - 1 =: 2R,      |w.pbar|^2 = A.P,

so `w.pbar` is a root of `t^2 - 2Rt + A.P`, and the rotation exists over a
field exactly when `sqrt(R^2 - A.P)` does. Both `R` and `A.P` are real and the
radicand is negative, so over `K = F(sqrt-3)` with `F = Q(m, sqrt33)`:

> the rotation lies in `K` **iff** `(R^2 - A.P) / (-3)` is a square in `F`.

And `F = Q(m)(sqrt33)` turns that into two square-root tests in the cubic
`Q(m)`, each screened for free by the norm being a rational square, then read
off the cubic's three real embeddings to fifty digits and confirmed exactly.
`Sa` is `zeta_6`-invariant and `u.Sa = (zeta_6.u).Sa`, so `q` runs over 66
orbit representatives rather than 397 points — **26136 pairs, 81 rotations**.

And they bite far harder than his six. Exact cross-edge counts:

    156, 156, 126, 126, 108, 108, 108, 108, 60, 60, 48, 48, 48, 48, 36, 36, ...

## `rho_4` is not one rotation among many

The unions built over `K` are built on *his* `Sa`, so `(2,0)` and `(-2,0)` sit
in every one of them — and the filtered pair scan never asked about them,
because `D = 16` is not closable over `K`. It should have. A hit would have
been spindleable one quadratic step away, over

    K(sqrt-15) = Q(m, sqrt-3, sqrt-11, sqrt-15),

and adjoining a quadratic to `Q(m)` cannot drop the residue degree at 5 below
3 — the prime with `f = 3` either stays inert, splits into primes still of
`f = 3`, or ramifies with `f = 3`. So that field still blocks, while carrying
`m` through `u`, which is exactly what de Grey's own field can never supply.

Asked of all 81: **the pair is free in every one.** A couple of seconds of
satisfiability each, against the 282 seconds of unsatisfiability proof `rho_4`
costs. Among every rotation `K` supplies that bites `Sa` at all, not one
forces his pair.

Which says what those six cross edges are worth. The `K` unions reach **156**
of them against his six and force nothing — at any `K`-closable distance, or
at his. **Six edges in the right place beat a hundred and fifty-six anywhere.**

## How far five is from six, measured rather than guessed

A pair is forced when the solver cannot separate it. Short of that, the *work*
it takes to separate it is a distance to forcing: a pair that comes apart in
no conflicts is wide open, one that costs tens of thousands is nearly pinned.
The scale is calibrated by the case where the answer is known.

| | conflicts |
|---|---|
| `Y` at four colours, the five distance-4 pairs that separate | 157, 4756, 12227, 16483, 35365 |
| `Y` at four colours, the pair that is **forced** | > 2 000 000 (budget exhausted) |
| `G` at five colours, **all 21358 pairs together** | **6410 in total**; 2044 cost anything; dearest 29 |

So `G`'s hardest pair at five colours costs **29** conflicts, against the
**157** of `Y`'s *easiest non-forced* pair at four, and the two million of the
one that is forced. The entire five-colour scan costs a fifth of what one easy
four-colour pair does. Five is not near six, and this is how near it is not.

And the forcing does not shrink. The ball of radius 1.5 about the segment
joining `(2,0)` and `(-2,0)` holds **773 of `Y`'s 791** vertices and the pair
comes apart — so the eighteen vertices *furthest* from the pair are load
bearing. Forcing is not a local phenomenon that a smaller gadget could carry,
and whatever forces at five colours will not be small either.

## `Y` has no slack: every vertex is essential to its forcing

A stratified sample of 61 of `Y`'s 789 non-pair vertices, taken by degree, and
**every one of them is essential** — delete it and `(2,0)`, `(-2,0)` take
different colours. Thirty-nine answered inside a 60000-conflict budget; the
other twenty-two answered the *same way*, in seconds, once the budget was
removed.

That last part is a lesson in itself. `solve_limited` gave up long before its
bound: vertices 184 and 359 came back undecided at 60000 conflicts and then
separated in three and seven seconds with no budget at all. **Every budgeted
"undecided" has to be rerun to the end before it means anything.** The error
points the safe way, though — giving up early produces *more* undecideds,
never fewer, so a scan reporting **zero** hard queries decided every one of
them, and the negatives elsewhere in this work stand untouched.

> **Corrected.** The sample was not the population. A full sweep of all 789
> non-pair vertices, no budget anywhere, finds **vertex 630 — degree 4 —
> slack**: `Y` minus it still forces the pair. So `Y` is **not**
> vertex-critical, and "every vertex is essential" holds only of the 61
> sampled. Sampling by degree took every thirteenth vertex and this one fell
> between. What survives is that `Y` is *nearly* minimal — one exception in
> the first 630 checked — not that it is minimal.

## The counting threshold, and exactly where it applies

A direction set of rank `r` over `F_n` blocks once it carries enough
independent lines: a random functional survives `L` of them with probability
`((n-1)/n)^L`, and there are `n^r` functionals, so

    L  >  r . log n / log(n/(n-1)),    which at n = 5 is 7.21 r.

It is a heuristic — the directions are structured, not random — so it is worth
checking against every verdict already established. **At the gate it calls
both known cases right:**

| | rank | lines mod 5 | threshold | predicts | truth |
|---|---|---|---|---|---|
| denominator-29 set | 12 | 120 | 87 | blocks | **blocks** |
| de Grey's `G` | 16 | 54 | 116 | escapes | **escapes** |

Below the gate it is inapplicable, and the reason is sharp. `G`'s directions
contain a vector **congruent to zero** mod 2, mod 3 and mod 4 — the set holds
`n` times one of its own members — so every `phi` kills it and the blocking is
trivial rather than statistical. At `n = 5` there is no zero residue among its
109, and the count governs.

So the prediction the threshold makes for the sixteen-rotation set — 880 lines
against a threshold of 693, and no zero residue — is worth the wait.

## Translates, never tried here — and the measurement finally moves

Every union in this attack was `G` with a **rotated** copy, because the
spindle needs a rotation. But the union that carries the *forcing* does not.
`G u (G + t)` is just as good a unit-distance graph, just as 5-chromatic, and
translates cost nothing arithmetically:

    a cross edge is  t = p - q - v    for p, q in G and v a unit direction,

so every difference of `G` shifted by any unit vector is a candidate. No
square has to lie in the field, no rotation has to exist. The family is vastly
larger than the rotations and it had gone completely unexamined.

The histogram over `G` — 21 million distinct translates, keyed on floats and
confirmed exactly — puts the best non-trivial one at 451 from a sample of 150
of the 1581 points. Measured exactly it gives **3026 points, 136 shared,
16820 edges, 1442 cross**. And then the solver cost, which is the quantity
that matters:

| | pairs | conflicts | dearest |
|---|---|---|---|
| `G` alone at five colours | 21358 | 6 410 | **29** |
| **two disjoint copies of `G`** (control) | 42716 | 13 301 | **28** |
| the translate union, 1442 cross | 44011 | **723 211** | **3 689** |
| a second translate union, 1440 cross | 43871 | 499 237 | 3 278 |

**The control is what makes this evidence.** Two copies of `G` a thousand
apart, where no cross edge is geometrically possible, cost exactly twice
`G`'s own total and their dearest pair does not move at all. So the 54-fold
jump in the total and the 132-fold jump in the dearest pair come **entirely
from the 1442 cross edges**, not from the instance being bigger.

For scale: `Y`'s *unforced* distance-4 pairs at four colours cost 157 to 35365
conflicts, and its forced one over two million. A single translate lifts `G`
out of "nowhere near" — 29 — and into the bottom of the band where forcing
actually lives.

Still no forced pair. But this is the first thing in the whole search that has
moved the measurement rather than the vertex count.

### The law I fitted to it, and how it broke

Three points — the control at 0 cross and 28, a glide reflection at 393 and
151, a translate at 1442 and 3689 — fit `dearest = 28 . exp(cross/L)` with
`L = 233` and `295`. At `L = 300` that put the forced regime, where `Y`'s own
forced pair sits above two million, at about **3350 cross edges**, between
depth 2 of the translate stack (2864) and depth 3 (4306).

**It broke at the first test.** Depth 3 carries 4306 cross, where the law
predicts 48 million; the dearest pair in 50 sampled came to **131 260** —
short by a factor of 365. And the variance at fixed crossing is large:

    1440, 1442, 1442, 1444 cross  ->  3278, 3689, 3184, 2279
    1528 cross                    ->  17 555

A fivefold jump for six percent more crossing. So the cross count does **not**
determine the cost — structure does — and no single exponent fits.

What survives is worth keeping: the cost grows steeply with crossing, the
control at zero cross is flat, and the best union so far — 1528 cross, dearest
17 555 — sits near the **top** of `Y`'s unforced band of 157 to 35 365 rather
than at its bottom. That is the closest anything in this search has come.

## Sampling, and a metric that finally has a calibration

Deciding whether a pair is forced by SAT costs the solver real time, and a
union of two copies of `G` offers about 44 000 candidate pairs. Separating
them all runs to roughly 700 000 conflicts and twenty minutes, so the census of
399 translates would have taken a week.

But a pair is forced only if it agrees in *every* proper 5-colouring, and one
colouring in which it differs settles it for good. Sampling colourings
collapses the candidate set geometrically — 44 414 pairs to zero in a dozen
samples — and only the survivors need a SAT call. The filter is sound in the
direction that matters: a separation comes with an explicit colouring as its
witness, so no forced pair can be filtered away. Twelve seconds a union
instead of twenty minutes, and a *stronger* verdict, because "zero survive"
proves there is no forced pair rather than reporting that none was found
inside a budget.

Diversity has to come from randomising the solver's saved phases. Cadical
ignores `set_phases` and hands back the same model every time — one distinct
colouring in eight tries — so it samples nothing; glucose honours them and
gives eight out of eight.

The point of a curve is that it can be calibrated, and `Y` is the calibration:
it forces a monochromatic pair in every proper 4-colouring, so its curve
cannot reach zero. The filter found that pair unaided — one of 10 647
candidates, by sampling alone, with nothing told to it about where to look.

| graph | colours | head rate ÷ (1/k) | tail rate | floor | forced |
|---|---|---|---|---|---|
| `Y` | 4 | 1.36 | **0.882** | 2 | **1** |
| `Y` | 5 | 1.07 | — | 0 | 0 |
| `G` | 5 | 1.16 | — | 0 | 0 |
| stack, depth 1 | 5 | 1.19 | — | 0 | 0 |
| stack, depth 2 | 5 | 1.21 | — | 0 | 0 |
| stack, depth 3 | 5 | 1.18 | 0.525 | 0 | 0 |

The head of the curve says almost nothing: it is dominated by generic pairs,
and generic pairs behave generically — everything at five colours sits between
1.07 and 1.21. The tail is the signal. `Y` at four colours decays at 0.882 a
sample and settles on a floor; everything at five crashes to zero by sample 7
to 9. Depth 3 of the stack is the first object in this search to grow a tail
at all, and it still reaches zero.

> **Corrected.** An earlier reading averaged ratios across marks that are not
> evenly spaced — 1, 2, 3, 5, 10, 20, 40 — mixing a two-sample step in with
> one-sample steps, which understated the rates (0.228 and 0.229 for depths 1
> and 2, against 0.238 and 0.242 computed from consecutive marks alone). The
> conclusion drawn from them, that stacking does nothing, was too strong. The
> head does barely move; the tail at depth 3 is new.

## Symmetrise first, then rotate

`Sa` is the 12-element dihedral orbit of `S` about the origin, and it is
exactly invariant: 397 points in, 397 out. That invariance is what makes
rotating it useful. Every point stays on its own ring, so a rotation by any
angle whose chord at that radius is 1 produces cross edges in bulk. Rotating a
lopsided graph produces nothing, which is exactly what the earlier scan found:
987 rotations of de Grey's field bite `G`, and the best of them contributes
four cross edges.

So close under the symmetry *before* rotating — and about the centre the graph
was actually built around. About the origin, `G`'s dihedral orbit is 6 × 1581
points and 6 × 7877 edges, to the last unit: six copies that never touch. `G`
does not live at the origin. It lives at `(-2,0)`, the pivot its two copies of
`Y` were turned about, and about that point its orbit is 13 873 points and
73 782 edges — five thousand points short of twelve disjoint copies.

`Y`'s own closure is smaller than it looks: 791 points become 1189, not 9492.
Rotating `Sb` by 60° gives `Sb` back, because `Sa` is 60°-invariant and `Sb`
is a rotation of `Sa`; so the whole dihedral orbit of `Y` is
`Sa ∪ Sb ∪ Sb'`, with `Sb'` the mirror rotation, and 397 + 396 + 396 = 1189.

## The ring has to pay twice

Turning a symmetric core about its own centre is the step from `Sa` to `Y`,
and the ring it turns on is spent twice over.

Once on the rotation itself. To make a ring of squared radius `D` produce
cross edges, the turn has to carry each of its points to distance exactly 1
from where it started, which means `cos t = 1 - 1/(2D)` and
`sin t = √(4D-1)/(2D)`. The field has to contain `√(4D-1)`.

Once on the spindle afterwards. The pair the construction is aiming at is the
*antipodal* pair on that ring, which sits at squared distance `4D`, and
forcing it is worth nothing unless it can then be spindled — which needs
`√(16D-1)`.

Asking for both at once is a savage filter, and the reason to trust it is that
it retrodicts de Grey's own choice. `Sa` has five rational closable rings —
1, 1/3, 5/9, 4 and 3. `D = 1` is the 60° turn and fixes `Sa`, so it is
degenerate. Of the rest **exactly one** passes both tests, and it is `D = 4`,
the ring de Grey used, whose antipodal pair `(2,0)`, `(-2,0)` is precisely the
pair `Y` forces.

It is not the populous ring. `D = 1` carries 30 of `Sa`'s 397 points and
`D = 4` carries six. Ranking rings by population — the obvious heuristic, and
the one tried here first — picks the wrong one. Population is not the
property; being spendable twice is.

Applied to `G*`, which is 5-chromatic and exactly dihedral and so plays `Sa`'s
role one level up: of 572 rings, twelve are rational and closable, and two pay
both costs — `D = 4` again, and `D = 17/2`, which `Sa` has no analogue of
(`ρ` by `√33`, spindle by `√135 = 3√15`). `D = 16`, where de Grey's own
doubling chain stopped for want of `√17`, still does not qualify.

So the five-colour step has two candidates rather than a search space, and the
pairs worth interrogating are the ones on the ring — a few dozen, not the 360
million of a 27 000-point union. Along the way, `rotation_joining(4)` turns
out to be exactly de Grey's rotation, `cos 7/8` and `sin √15/8`, and it
carries `Sa` onto `Sb`, all 397 points of it.

## Forcing is monotone, and that cuts both ways

A pair forced in `H` is forced in every graph containing `H`: each proper
colouring of the larger restricts to one of the smaller, so a pair that agrees
in all colourings of `H` agrees in all colourings of anything built on it.
Growth can create forcing; it can never destroy it.

That answers a question for free. The dihedral closure `Y*` contains `Y`, so
it forces `Y`'s pair, and since `Y*` is invariant under the 12-element group
which carries `(2,0)`, `(-2,0)` to the antipodal pairs of the ring of squared
radius 4, all six of those are forced. A sampling-and-SAT sweep of `Y*` had
spent twenty-five minutes on the first of them before it was stopped.

The other direction stings more. A union that forces nothing has *no subgraph
that forces anything* — so every negative recorded here is a negative about
everything inside it, which is a large claim cheaply bought, and it means a
search that only ever grows its graphs is spending its budget in the wrong
place. `G*` has 13 873 points and forces nothing; `Y` has 791 and forces a
pair. Size is not the variable.

## The recipe, driven only by the criterion, rebuilds de Grey's graph

Start from `Sa` and the criterion alone, knowing nothing about the answer. Of
`Sa`'s five rational closable rings exactly one pays both costs, `D = 4`, and
that single choice fixes everything downstream with no further decisions:

| step | what the criterion forces |
|---|---|
| `ρ` | `rotation_joining(4)` about `Sa`'s centre — `cos 7/8`, `sin √15/8` |
| `Z` | `Sa ∪ ρ(Sa)`, which forces the ring's antipodal pair |
| pivot | one end of that pair, `(-2,0)` |
| `σ` | `rotation_joining(16)` about the pivot — the pair is at squared distance `4D = 16` |
| `W` | `Z ∪ σ(Z)` |

Then, measured rather than assumed:

- `ρ(Sa) = Sb`, all 397 points;
- `A = (2,0)` and `σ(A)` come out at squared distance **exactly 1**;
- `Y ∪ σ(Y)`, turned by `π/2 - arcsin(1/8)` about the pivot, **is `G`** —
  1581 of 1581 points, and `|G| = 1581`.

That last line is the validation. de Grey builds `G` as `Ya ∪ Yb`, two turns of
`Y` through `π/2 ± arcsin(1/8)`; those two angles differ by `2 arcsin(1/8)`,
which is precisely `σ`. His pair of turns and this recipe's single turn
describe the same configuration, so the recipe lands on his graph exactly
rather than on something merely like it.

`W` therefore contains a rotated copy of `G` and cannot be 4-coloured — a
proof by containment, with no solver anywhere in the argument.

What this licenses is the same template one level up, with `G*` in `Sa`'s place
and its two doubly-usable rings, `D = 4` and `D = 17/2`, in place of the one.
What it does not license is optimism about the outcome: the criterion says
where to look, not that anything is there.

## The same template, one level up, does not climb

`G*` is the dihedral closure of `G` about its own pivot: 13 873 points,
5-chromatic because it contains `G`, and exactly invariant under the
12-element group. That is `Sa`'s role one level up, and the recipe that
rebuilds de Grey's graph from `Sa` can be run on it unchanged.

Geometrically it runs through without a hitch. `ρ = rotation_joining(4)` about
the pivot gives `Z = G* ∪ ρ(G*)` at 27 673 points; the ring's antipodal pair
sits at squared distance 16; `σ = rotation_joining(16)` about one of its ends
puts `A` and `σ(A)` at squared distance **exactly 1**, as it must; and
`W = Z ∪ σ(Z)` is 55 345 points and 314 283 edges.

And `W` is 5-colourable. 842 373 conflicts to find the colouring — sixteen
times what `G*` alone costs and an order of magnitude past anything else here
— but found. So `Z` does not force the antipodal pair on de Grey's own ring at
five colours.

The contrast with the level below is the measurement, not the verdict:

| | `Z₄ = Sa ∪ ρ(Sa)` at 4 | `Z₅ = G* ∪ ρ(G*)` at 5 |
|---|---|---|
| points | 793 | 27 673 |
| antipodal pairs surviving 14 samples | **6 of 6** | — |
| pairs agreeing in every sample | 75 (35 closable) | — |
| spindle lands at distance 1 | yes | yes |
| spindled union colourable | **no** (that is `χ ≥ 5`) | **yes**, 842 373 conflicts |

The recipe is not what fails. It reproduces de Grey's graph exactly one level
down and its geometry is exact one level up. What fails is that `G*`'s
5-colourings are not rigid the way `Sa`'s 4-colourings are — and closing under
the symmetry, which was the one structural lever available, did not make them
so.

## The census closes at zero, and it was the wrong thing to count

All 399 translates are done — each unioned with `G`, each interrogated for a
forced pair at five colours — and the answer is zero. Not a budget running
out: every candidate pair in every union was separated by an explicit sampled
colouring, so each negative is witnessed, and monotonicity extends it to every
subgraph of every union. Cross counts ran from 1552 at the top of the census
down to 126 at the bottom; the candidate sets, 43 000 to 46 000 pairs a union,
collapsed to nothing in eight to fifty-five samples. 4773 seconds for the lot.

And the quantity being counted was never the right one. `Z₄ = Sa ∪ ρ(Sa)` has
3954 edges where two loose copies of `Sa` have 3948 — so de Grey's forcing at
four colours is produced by **six** cross edges. The translate unions here
carried 1552 and the stacks 4306.

The obvious repair is that six edges can only close a structure that is nearly
closed already, so the real quantity would be how constrained a single copy
is. That is wrong too, and the measurement is flat about it:

| graph | colours | pairs agreeing in all 14 samples |
|---|---|---|
| `Sa` | 4 | **0** |
| `Sa ∪ ρ(Sa)` | 4 | **75** (35 closable, incl. all 6 antipodal) |
| `Y` | 4 | 20 (1 closable — the forced one) |
| `Sa` | 5 | 0 |
| `G` | 5 | 0 |
| `G*` | 5 | 0 |

`Sa` alone is completely free. Nothing is nearly closed. Six edges take a
graph with no agreeing pairs at all to one with seventy-five, and the pair de
Grey needs is among them.

So forcing does not accumulate; it arrives. No quantity measured anywhere in
this search — cross edges, agreement, size, solver conflicts — rises towards
it beforehand, which means there is no gradient for a search to climb. That is
a real constraint on method, not a complaint: candidates have to be *proposed*
by structure and then tested, and the ring criterion is exactly such a
proposer.

That `G*` is free at five colours is therefore not evidence against it. `Sa`
is equally free at four, and forcing still arrived when it was rotated.

## Past where the chain stopped: adjoining √17

de Grey's doubling chain is `D = 1, 3, 4, 16`, and it halts at 16 because the
next step wants `√(16·16 - 1) = √255 = √(3·5·17)` and his field has no `√17`.
That field was forced on him by the chain, not chosen, and nothing obliges a
search to stay inside it.

`G*`'s ring `D = 16` pays its two radicals separately. `ρ` needs
`√(4·16-1) = √63 = 3√7`, already present — `ρ` is `31/32 + i(3/32)√7`, the
same turn that served as the *spindle* at `D = 4`. Only the spindle of the
antipodal pair, at squared distance 64, needs `√255`. So the extension buys
one step at the very end, and the copy it produces is still an exact
unit-distance graph: its coordinates live in a 32-dimensional field instead of
a 16-dimensional one.

| ring | field | shared | `Z` | `W` | edges | conflicts | 5-colourable |
|---|---|---|---|---|---|---|---|
| `D = 4` | `K` | 73 | 27 673 | 55 345 | 314 283 | 842 373 | yes |
| `D = 17/2` | `K` | — | 27 745 | 55 489 | — | 169 887 | yes |
| `D = 16` | `K(√17)` | 6 937 | 20 809 | 41 617 | 221 353 | 136 144 | yes |

All three land exactly — `A` and `σ(A)` at squared distance 1 every time — and
all three colour. The structural programme on `G*` is exhausted, cleanly.

One more intuition dies on the way out. `D = 16` is the ring whose rotation
overlaps `G*` with itself most — 6937 shared points, a third of a copy,
against 73 for `D = 4` — and its spindled union is the *easiest* of the three
to colour. Overlap does not predict hardness either.

## The control, and what it rules out

A negative is worth what the method behind it is worth, so the pivot scan was
run again on `Sa` at four colours, unchanged: every pivot orbit, every
rational closable ring about it, the rotation carrying that ring to distance
1, the same twelve sampled colourings and the same bucketed agreement filter.

The first union it looked at:

```
pivot 0, D = 4: 793 points, 6 cross edges, 211 agree, 28 closable
```

Pivot 0 is the origin, `D = 4` is de Grey's ring, and 793 points with six
cross edges is `Sa ∪ Sb` exactly. **The scan rediscovers his construction
unprompted, as the first thing it tries** — and finds others besides: 256
agreeing pairs at pivot 7 with `D = 3`, 209 at `D = 1/3`, 148 at `D = 5/9`,
and 22 from a union carrying a *single* cross edge.

Against which, at five colours: 12 199 (pivot, ring) candidates over `G`, 44
distinct rings that actually bite, exact cross counts to 812, and **zero**
agreeing pairs in all but one — which had one, at a distance that cannot be
closed.

So the search is not what fails. The negative at five colours is a statement
about five colours.

## Why, as far as the measurements reach

The first explanation was criticality: `Y` is nearly 4-critical, so its
colourings are scarce, while `G` is 5-chromatic on 1581 vertices where about
500 suffice. It does not survive contact with the numbers.

> **Withdrawn.** `χ(Sa) = 4`, measured — not 3-colourable in 21 conflicts,
> 4-colourable in 909 — so the four-colour core does sit at its threshold, as
> `G` does at five. But `Sa` reaches `χ = 4` on **397** vertices where the
> Moser spindle does it on **seven**, fifty-seven times over, while `G`
> reaches `χ = 5` on 1581 where ~500 suffice, three times over. The graph
> that pins 211 pairs is the more redundant *by a factor of twenty*.
> Redundancy is not the variable.
>
> **And `G` is not redundant at all.** Nineteen of thirty probed vertices are
> essential — `G - v` is 4-colourable — with an explicit verified colouring
> for one of them (0 monochromatic edges of 7869, every one of 1580 vertices
> with exactly one colour). `G` is *nearly vertex-critical*, and its
> five-colour relation is still exactly its edge set. That is a stronger
> statement than the one withdrawn: the negative does not rest on `G` being
> loose. (No contradiction with the literature — 1581 is already de Grey's own
> reduction of his 20 425, and the smaller graphs come from fresh search, not
> from deleting vertices here.)

What is left is the plane's, not the graph's. A unit-distance graph in the
plane has no clique larger than a triangle. Against four colours a triangle
spends three and leaves one spare; against five it spends three and leaves
two. Every local structure that propagates constraint — triangle, rhombus,
spindle — works against twice the slack, and the measurements agree
uniformly: at four colours six cross edges pin 211 pairs and one cross edge
pins 22, while at five colours 812 pin nothing.

That is an explanation fitted to the negatives, not a theorem. What it
predicts is that no amount of ingenuity with rotations of *these* graphs
closes the gap: the search has to find local structure that constrains five
colours, and the plane does not obviously provide any.

## The one measurement that explains all the negatives

A graph constrains its colourings through two relations: pairs forced to
*agree*, and pairs forced to *differ*. Edges supply the second for free, so
the question is what survives beyond them. Both halves can be filtered the
same way, run in opposite directions — a pair that differs in some sampled
colouring cannot be forced to agree, and a pair that agrees in one cannot be
forced to differ — and every survivor put to the solver.

| graph | colours | pairs | chance | candidates | ratio | verified same / different |
|---|---|---|---|---|---|---|
| `G` | 5 | 1 248 990 | 5 898 | 6 502 | **1.10** | **0 / 0** |
| `Y` | 5 | 312 445 | 1 475 | 1 659 | **1.12** | **0 / 0** |
| `Sa` | 5 | 78 606 | 371 | 496 | 1.34 | **0 / 0** |
| `Sa` | 4 | 78 606 | 79 | 1 548 | **19.63** | counts only |
| `Y` | 4 | 312 445 | 314 | 6 871 | **21.92** | counts only |

"Chance" is `((k-1)/k)²⁴`, the rate at which an unconstrained pair survives
twenty-four samples. At four colours these graphs sit **twenty times above
it**; at five they sit *at* it, and the verification there is absolute rather
than statistical: all 6502 of `G`'s candidates were checked individually, and
every one is free.

> **Careful.** The four-colour excess is *correlation*, not forcing. Forty of
> `Sa`'s 1548 candidates were drawn at random and put to the solver with no
> budget: all forty are free. Two controls fix the distinction — a rhombus at
> three colours has one non-edge and it *is* forced-same, so the test does
> find constrained pairs; the Moser spindle at four is 4-critical with ten
> non-edges and not one is constrained, so criticality alone guarantees
> nothing. What the table shows is that at four colours these colourings are
> strongly correlated and at five they are indistinguishable from
> independent. Forcing is absent from both bare cores — de Grey's pair lives
> in `Sa ∪ ρ(Sa)`, not in `Sa`. Correlation is the raw material; the rotation
> converts it. At five colours there is nothing to convert.

> **`G`'s colour relation at five colours is exactly its edge set.** No pair
> of non-adjacent points is constrained in either direction, in any proper
> 5-colouring.

That single fact accounts for every negative in this work at once — the
translates, the stacks, the pivot unions, the symmetric closures, the
spindles. None of them failed for want of size, crossing, or the right field.
They failed because there was nothing to work with: **a rotation of a graph
with no colour relation has no relation to combine.**

The rainbow search agrees. `forced.py` identifies a 5-rainbow — five points
pairwise forced onto different colours — as what `χ ≥ 6` would need, and since
the plane's clique number is 3 it must use pairs forced apart at distances
other than 1. There are none: of `G`'s 2840 triangles, four have a vertex
avoiding all three colours across 24 samples, and not one survives
verification. Not even a *4*-rainbow exists.

## The same graph, the same samples, only the colour count changes

Every comparison above moves two things at once: a four-colour graph against a
five-colour one, of different sizes and different constructions. One pair of
numbers does not.

| | candidates | chance | ratio |
|---|---|---|---|
| `Sa` at **four** colours | 1548 | 79 | **19.6×** |
| `Sa` at **five** colours | 496 | 371 | **1.34×** |

Three hundred and ninety-seven points, 1974 edges, twenty-four samples, one
graph. The only thing that differs is whether the solver is handed four
colours or five, and the correlation in its colourings collapses by a factor
of fifteen.

That is the finding in its cleanest form. It is not about de Grey's
construction, not about size, symmetry, the field or the crossing: **a
unit-distance graph whose colourings are strongly correlated at four colours
has colourings indistinguishable from independent at five.** The fifth colour
is enough slack to decouple them, and a rotation of a decoupled graph has
nothing to combine.

## The ladder, and why six is hard

One measurement, twenty-four samples, three graphs, each at its own chromatic
number and above it:

| | `k=3` | `k=4` | `k=5` | `k=6` |
|---|---|---|---|---|
| triangular lattice (`χ=3`) | **11 014×** | 2.2 | 0.9 | — |
| `Sa` (`χ=4`) | — | **16.8×** | 1.4 | 1.1 |
| `G` (`χ=5`) | — | — | **1.1×** | 1.0 |

At `k = χ` the correlation collapses as `χ` rises: **eleven thousand at three
colours, seventeen at four, one at five.** One colour above `χ` it is always
about one — 2.2, 1.4, 1.0 — so a single spare colour already decouples
everything, at every level.

The lattice validates the instrument on the way past. Its proper 3-colouring
is unique up to permuting the colours, so two points differ in every colouring
exactly when they lie in different classes, and for three classes of ~133 that
is `1 - 3·C(133,2)/C(400,2) = 66%`. Measured: 52 212 of 78 679 non-edge pairs.
Also 66%. The filter recognises the uniqueness with nothing told to it.

> So the difficulty of `χ(ℝ²) ≥ 6` is not a matter of finding the right graph.
> The plane's unit-distance graphs **stop constraining their own colourings
> somewhere between four colours and five**, and by five there is nothing left
> to constrain with. Every negative recorded in this work is a corollary of
> that table.

(`Sa` at four reads 16.8 here and 19.6 under a different seed; the order of
magnitude is the reading, not the digit.)

### The instrument check the ladder rests on

A correlation ratio inflates whenever the sampler returns near-identical
colourings — twenty-four copies of one colouring make every pair look
constrained — and that failure is real here: about one random subgraph of `Sa`
in forty returns twenty-four colourings differing on two per cent of vertices
and scores **700**. Renaming does not catch it, since colourings differing in
three vertices are still distinct tuples. Distance does.

| graph | `k` | ratio | samples disagree on | independent |
|---|---|---|---|---|
| triangular lattice | 3 | 11 014 | **0.000** | 0.667 |
| `Sa` | 4 | 24.0 | 0.652 | 0.750 |
| `Sa` | 5 | 1.2 | 0.725 | 0.800 |
| `Y` | 4 | 25.4 | 0.598 | 0.750 |
| `G` | 5 | 1.1 | **0.762** | 0.800 |

The lattice's zero is not a failure but the answer: its 3-colouring is unique
up to permutation, so twenty-four samples *must* coincide, and that is exactly
where its ratio of eleven thousand comes from. The rest are well mixed — `Sa`
at 87% of independent, `G` at 95% — so their ratios measure the graphs, not
the solver. (The spread sitting below the independent value throughout is the
thing being measured, not a defect: proper colourings of a constrained graph
are not independent random assignments.)

## The gadget is the unit, and at five colours it is seventy times bigger

The triangular lattice is rigid at three colours because every triangle spends
all three. At four a triangle leaves one spare, so something bigger must
propagate — and the smallest 4-chromatic graph is the Moser spindle: seven
vertices, two unit rhombi hinged at a point with their far diagonals at
distance 1. Counted directly:

| graph | `χ` | points | spindles | per point |
|---|---|---|---|---|
| triangular lattice | 3 | 400 | **0** | 0.00 |
| `Sa` | 4 | 397 | 576 | 1.45 |
| `Y` | 4 | 791 | 1152 | 1.46 |
| `G` | 5 | 1581 | 2304 | **1.46** |

The lattice has none, exactly as it must — it is 3-colourable and a spindle is
not — which is what makes the counter worth trusting elsewhere. And de Grey's
whole family carries one density, 1.45 per point, inherited rather than
achieved: `G` is built from `Y` and `Y` from `Sa`.

That is where `Sa`'s correlation at four colours comes from, and why `G`'s does
not survive at five. **A spindle is a 4-*critical* gadget**: it pins four
colours and leaves slack against five. The unit that would pin five is a
5-critical subgraph, and the smallest known is about five hundred vertices
against the spindle's seven.

Which says what scale would be needed rather than that none would do. To carry
5-critical gadgets as densely as `Sa` carries spindles takes roughly `500/7`
times as many points — `397 × 71`, about **28 000**.

`Z = G* ∪ ρ₄(G*)` has **27 673**, and is being measured.

## How the forcer grows, and the scale six would need

The spindling lemma turns a forced pair at `k` colours into a
`(k+1)`-chromatic graph, so the object whose size matters is the **forcer**:
the smallest graph carrying a pair monochromatic in every proper
`k`-colouring, at a distance the field can close.

| `k` | forcer | vertices | minimal? |
|---|---|---|---|
| 3 | the rhombus | **4** | yes — a triangle has no non-adjacent pair to force |
| 4 | `Y` | **791** | nearly — 787 of 789 non-pair vertices are individually indispensable |

A factor of **198**. If the next step costs the same, a five-colour forcer
runs to about **157 000 vertices** — and everything built in this session tops
out at 55 345.

Two points are two points, and this is an extrapolation rather than a theorem.
But both ends are measured rather than assumed, and it agrees with everything
else here: with the gadget count, where the 4-critical spindle is seven
vertices and the 5-critical unit is about five hundred; with the ladder, where
correlation at `k = χ` falls 11 014 → 24 → 1.1; and with the relation, which
at five colours is empty. Four independent measurements pointing at the same
wall.

## The mechanism, confirmed — and three escapes that fail

Three families, ten objects, spindles per point against correlation at four
colours:

| object | spindles/point | ratio at 4 |
|---|---|---|
| triangular lattice | 0.000 | 2.2 |
| lattice + 1 hinge | 0.000 | 2.0 |
| lattice + 4 hinges | 0.004 | 1.2 |
| `Sa` thinned to 0.4 | 0.289 | 1.3 |
| `Sa` thinned to 0.6 | 0.534 | 1.7 |
| `Sa` thinned to 0.7 | 0.705 | 2.4 |
| `Sa` thinned to 0.8 | 0.984 | 5.0 |
| **`Sa`** | **1.451** | **24.0** |
| `Y` | 1.456 | 25.4 |

Monotone end to end, across a lattice, a spindled lattice and thinned copies
of de Grey's core.

> **Corrected — the mechanism is confounded.** Thinning removes *edges* along
> with spindles, and average degree tracks the ratio better than spindle
> density does: Spearman +0.782 against +0.685, with the two predictors
> themselves correlated at +0.867. Worse, the data contain a control the first
> reading walked past. At average degree ≈ 5.6 there are five objects whose
> spindle density runs 0.000 → 0.534, and their ratios are 2.2, 2.0, 1.5, 1.2,
> 1.7 — **no trend at all.** At fixed degree, spindles do nothing.
>
> What survives is weaker: within a fixed colour count, correlation rises with
> the density of *constraints*, and edges are the constraints. Across colour
> counts neither predictor works — `Sa` and `G` have average degrees 9.94 and
> 9.96 and ratios 24.0 and 1.1. Only the ladder isolates the variable, by
> holding the graph fixed.

(An aside worth keeping: **`lattice + 1 hinge` is 4-chromatic and contains no
Moser spindle at all.** The count and the chromatic number are different
questions.)

Three ways out of the ladder were tried, and all three fail:

- **Size.** `G*` at 28× the minimum, sixty samples over 96 million pairs:
  ratio **1.14**, against `G`'s 1.10 at 3×. The five-colour size curve is flat
  throughout — 1.10, 1.18, 1.22, 1.14.
- **Base.** The lattice sits a thousand times above `Sa` in correlation, and
  its unique 3-colouring makes `(0,0)`,`(3,0)` a forced pair at distance 3
  with `√35 = √5·√7` in the field. Spindling it works perfectly — 721 points,
  not 3-colourable — and inherits **nothing**: ratio 1.6 at four colours,
  *below* `Sa`'s 24.
- **Hinges.** Stacking spindles on the lattice lowers it: 2.0 → 1.5 → 1.4 →
  1.2, because the added copies carry no gadgets of their own (0.004 per
  point against `Sa`'s 1.451).

## And the last piece: `G` contains one 5-critical subgraph, not thirty

The mechanism needs gadgets *at density*. `Sa` carries 576 Moser spindles on
397 points — ten memberships per point — and for 500-vertex gadgets to match
that, a graph would need about `n/50` distinct ones: thirty-two inside `G`.

It has one. If `G - v` is **4-colourable**, then `v` lies in *every* 5-critical
subgraph, and that is the cheap side of the query, since the solver need only
exhibit a colouring. Thirty random vertices, 400 000 conflicts each:

| | count |
|---|---|
| essential (`G - v` is 4-colourable) | **19** |
| dispensable (`G - v` still 5-chromatic) | **0** |
| undecided within the budget | 11 |

Nineteen proved, none refuted. So every 5-critical subgraph of `G` contains at
least those nineteen and, by proportion, at least 63% of its 1581 vertices —
about a thousand. The density of five-colour gadgets in `G` is therefore at
most **0.001 per point**, against the spindle's **1.45**. A factor of fourteen
hundred, and the account closes.

(The budget is safe-sided in the direction used: it can fail to find a
colouring but never invent one, so every "essential" verdict is sound. The
eleven undecided are genuinely open and counted neither way.)

## Criticality and correlation run opposite

The criticality diagnosis was withdrawn once already, on the weak grounds that
the graph which pins pairs is the more redundant. Measuring criticality
directly finishes it off, and the other way round from the intuition this
search began with:

| graph | `k` | one deletion drops `χ`? | correlation at `k` |
|---|---|---|---|
| `Sa` | 4 | **0 of 40** — never | **24.0** |
| `Y` | 4 | **0 of 40** — never | 25.4 |
| `G` | 5 | **19 of 30** — usually | **1.1** |

`Sa` and `Y` are as far from critical as a graph can be, and carry the
strongest colour relations measured here. `G` is nearly vertex-critical and
carries none.

In hindsight that is the right way round. **Critical means minimal** — exactly
enough constraint to force the chromatic number and nothing to spare — so
everything not load-bearing is free. It is the *redundant* structure that
correlates.

Which says the five-colour search cannot be fixed by finding a leaner
5-chromatic graph. Leaner is the wrong direction. What forced de Grey's pair
was `Sa`'s **surplus** — 397 vertices where seven suffice, 576 spindles packed
into them — and a five-colour object with that surplus has to be built, not
trimmed.

## The fifth colour does not shift the curve — it flattens it

With the gadget story confounded, what survived was that correlation rises
with the density of *constraints*. The controlled version: thin two graphs by
the same procedure and seeds, match their average degrees, and change only the
number of colours.

| average degree (`G` / `Sa`) | `G` at **five** | `Sa` at **four** |
|---|---|---|
| 9.96 / 9.94 | **1.1** | **24.0** |
| 8.06 / 8.11 | 1.0 | 5.0 |
| 6.88 / 7.14 | 1.0 | 2.4 |
| 6.07 / 5.66 | 0.9 | 1.7 |
| 4.95 / 4.87 | 0.8 | 2.1 |
| 3.83 / 3.84 | 0.6 | 1.3 |

At four colours the ratio climbs from 1.3 to 24 across that range. At five it
is **flat at one throughout**, drifting *below* one at low degree — which is
what noise around independence looks like.

> Constraint density is not weakened at five colours. It **stops operating**.
> Adding edges correlates a four-colour graph's colourings and does nothing at
> all to a five-colour graph's.

That is the cleanest form of everything above: same thinning, same seeds, same
samples, matched degrees, only the colour count differing. And it explains,
without any appeal to gadgets, why every construction here failed — translates,
stacks, pivot unions, symmetric closures and spindles all add points and
edges, and at five colours that is the one lever measured to do nothing.

(The four-colour series is monotone down to a ratio of about 2 and inverts
once below it — 1.7 at degree 5.66 against 2.1 at 4.87 — where the values sit
near one and the noise is the size of the signal. The 251.4 at degree 8.97 is
the sampler artefact recorded above, not a data point.)

## Surplus does not predict either

The last hypothesis standing was **surplus** — that correlation needs a graph
many times larger than the minimum for its own chromatic number. `Sa` is 397
points where seven suffice for `χ = 4` (57×) and scores 24; `G` is 1581 where
~500 suffice (3×) and scores 1.1. `Z` at 55× was being measured to test it, at
something like twelve hours.

The data already in hand refute it. Ordering the four-colour objects by
surplus:

| surplus | ratio | degree |
|---|---|---|
| 34× | 1.7 | 5.66 |
| 57× | **24.0** | 9.94 |
| 103× | 2.0 | 5.60 |
| 113× | **25.4** | 9.96 |
| 257× | 1.2 | 5.61 |

Surplus runs 34 → 257 and the ratio goes 1.7, 24.0, 2.0, 25.4, 1.2 — no order
at all. The degree column separates them perfectly: the two ratios above 20
are exactly the two objects at degree 9.95, the three below 2.1 exactly the
three at 5.6.

So within four colours degree predicts and surplus is irrelevant; at five
colours degree is flat. Neither axis leads anywhere, and the `Z` measurement
was stopped rather than spend half a day placing a point on one that carries
no signal.

## Two extrapolations to the scale six would need — and they disagree by eighty

**Through degree.** The four-colour ratio rises roughly exponentially above
degree eight — 5.0 at 8.11 and 24.0 at 9.94, a slope of 0.857 per degree. At
five colours the curve is flat at one up to the highest degree reached here,
10.64. If the five-colour curve shares that slope and simply starts later,
reaching a ratio of 24 takes **degree ≈ 14.3**. Average degree grows very
slowly with size in this family — 9.96 at `G`'s 1581 points, 10.64 at `G*`'s
13 873, 11.36 at `Z`'s 27 673, fitting `9.96 + 0.49 ln(n/1581)` — which puts
degree 14.3 at about **1.3 × 10⁷ points**.

**Through the forcer.** The rhombus forces at three colours on 4 vertices and
`Y` at four on 791 — a factor of 198 — and one more such factor gives about
**157 000**.

They disagree by a factor of **eighty**, and that is the honest headline. Each
is an extrapolation from two or three points; one assumes the five-colour
curve shares the four-colour slope, the other that the forcer keeps growing by
the same factor, and nothing supports either. Quoting one figure alone would
be quoting the assumption rather than the data.

What they agree on is the only part worth having: the scale is somewhere
between a hundred thousand and ten million points. Everything built in this
session tops out at 55 345.

## The correlation ratio is not a proximity-to-forcing metric

Breaking the degree ceiling looked like the way out. `Sa`'s family tops out
near degree 11, and Erdős's lattice — the integer grid scaled by `1/√r`, where
two points are at distance 1 exactly when `dx² + dy² = r`, so the degree is
`r₂(r)` and is chosen by arithmetic — reaches 17.6 easily. At five colours it
scores **8.7, 12.7, 26.4** where `G` at comparable degree scores 1.1.

They are all **2-chromatic**, and not by accident.

> `dx² + dy² = r` forces `dx + dy ≡ r (mod 2)`. For **odd `r`** exactly one of
> `dx`, `dy` is odd, so every edge flips the parity of `i + j`. For
> **`r ≡ 2 (mod 4)`** both are odd, so every edge flips the parity of `i`. And
> `r ≡ 0 (mod 4)` is a scaled copy. A parity is a proper 2-colouring every
> time — **the integer lattice at a single squared distance is always
> bipartite**, however large its degree.

Confirmed on eight values of `r` up to degree 19.5 and 25 281 points: `χ = 2`
throughout, including the four with even-parity representations that looked
like they should break it.

So a graph can score **26.4** at five colours and be incapable of forcing
anything whatsoever. The ratio measures *local correlation*, which rises with
degree in any graph at all; it does **not** measure proximity to forcing.

> **This qualifies much of what is above.** The ladder, the degree curve and
> the gadget table all describe that weaker quantity, and the two were run
> together without being separated. What is unaffected is everything verified
> rather than sampled: `G`'s colour relation at five colours is exactly its
> edge set — all 6502 candidates put to the solver, every one free — and `Y`
> remains the only graph here with a forced-*same* pair, which is what the
> spindle actually needs.

## The exact test, and what it retires

Forced-same is not a quantity to estimate. The pair `(i, j)` takes one colour in
every proper `k`-colouring exactly when the graph with the edge `(i, j)` added is
not `k`-colourable, and colour symmetry collapses the `k(k-1)` ordered colour
pairs to a single normal form: assume `c(i) = 0` and `c(j) != 0`, and read the
answer off one SAT call. `hn.homcol.forced_same` is that call.

> **Corrected.** The preceding section ranks graphs by their best non-edge pair
> over thirty-two sampled colourings, and a hill-climb was built on that ranking:
> scan unions `G u rho(G)`, take the maximum over every non-edge pair, watch it
> climb. It did climb — 21, 22, 23, 24, 25 over the first fifty unions — and the
> climb is free. The null control is two copies of `G` translated a thousand
> apart, so **not one edge crosses between them**: same vertex count, same clause
> count, same search, zero coupling. It reaches 23 and 24, against 21 and 22 for
> `G` alone. Twice the vertices is four times the pairs, and the maximum of four
> times as many `Binomial(32, p)` draws is higher for nothing; a solver under 5%
> phase randomisation also returns less diverse colourings on a bigger instance,
> lifting every pair at once. The winning union had **one** cross edge and its
> winning pair lay entirely inside the original copy, which was the tell. The
> graded metric comparing equal-sized graphs at equal sample counts stands; the
> ranking across sizes does not.

The exact test is also faster than what it replaces, by three orders of
magnitude. `G`'s entire closable-pair census — every non-edge pair whose squared
distance is rational *and* whose spindle rotation the field admits — is 21344
pairs, and it runs in twenty-one seconds:

| | |
|---|---|
| pairs at a rational squared distance | 44341 |
| distinct rational squared distances | 106 |
| closable ones | 36 |
| pairs they carry | 21344 |
| **forced at five colours** | **0** |

Complete, not sampled. And forcing survives adding vertices, so no subgraph of
`G` carries a forced closable pair either.

## de Grey's forced pair, identified

Everything above had guessed at what his forcer forces. The exact test made
asking cheap, and the answer is what the ring criterion predicted, to the letter.

`Sa` is the twelve-element dihedral closure of `S` about the origin, and it
carries a ring of squared radius 4. The rotation that makes that ring bite itself
is `cos 7/8, sin sqrt(15)/8` — it wants `sqrt(4D - 1) = sqrt(15)`. `Sb` is its
image, and `Y = Sa u Sb` less two points forces the ring's **antipodal** pair
`(-2, 0), (2, 0)`, at squared distance `4D = 16`, whose spindle rotation wants
`sqrt(16D - 1) = sqrt(63) = 3 sqrt(7)`. Both radicals are in the field. That is
the ring paying twice, and it is why `D = 4` and nothing else.

| | |
|---|---|
| `Y` at four colours | **forced same** (UNSAT, 210 s) |
| `Y` at five colours | free — the control |
| `Sa` at four, before the bite | free — the rotation makes it |
| `Y`'s vertices at squared distance 16 from `(-2,0)` | 1 |

The spindle then turns about **one end** of that pair, and `build_G`'s pivot is
`(-2, 0)`: an end, not a midpoint. Its two rotations are `pi/2 -+ arcsin(1/8)`,
and their composition has `cos 31/32, sin sqrt(63)/32` — the `D = 16` spindle
rotation exactly. The two symmetric turns are one spindle written evenly. That
identity is checked in the tests, not asserted here.

## The bottleneck is arithmetic, not scale

The template wants a ring that pays twice. De Grey's field admits twenty-two such
`D` among the rationals with numerator and denominator at most forty — `2/7`,
`2/5`, `4/9`, `1/2`, `8/7`, `4`, `17/2` and more.

`G` populates one of them. Scanning every vertex of `G` and four thousand
midpoints as the centre, the richest doubly-usable ring anywhere in `G` holds
**twelve points** — which is exactly the ring `Sa` already had. Four times the
size bought no extra coupling, so the bite at five colours runs with the same
twelve cross edges that sufficed at four, against a harder problem. Scale was
never the binding constraint. Ring population is.

Two levers raise it. The first is the bite itself: `|1 - rho| = 1/2` for `D = 4`,
so a radius-2 point and its image are one apart, and so are that image and *its*
image. Iterating `rho` threads a path along the circle, one per point of the
orbit already there, and `arccos(7/8)` is not a rational part of a turn, so the
paths never close. Centred at `G[0]`, where `G`'s ring actually is, the ring goes
12, 24, 36, 48 and the antipodal pairs 12, 18, 24 — at 2372 extra vertices a
step. Centred at the origin it goes 1, 2, 3, 4, 5, 6, because `G` has a single
vertex at radius 2 from the origin. The centre is not a detail.

The second lever is free. **Adjoining a radical costs no vertices**: the points
of `G` do not move, and only the rotations need the new square root. Censusing
every rational ring at every vertex centre and asking which single adjunction
turns the biggest one usable:

| adjoin | unlocks | points on the ring |
|---|---|---|
| `sqrt(17)` | `D = 5/3` | **48** |
| `sqrt(13)` | `D = 1/3` | 36 |
| `sqrt(71)` | `D = 5/9` | 24 |
| — (de Grey's own field) | `D = 4` | 12 |

`D = 5/3` is the one to want, and its arithmetic is clean: `4D - 1 = 17/3`, whose
squarefree part is `51 = 3 * 17`, so it is the **bite** that wants the new
generator; `16D - 1 = 77/3`, squarefree part `231 = 3 * 7 * 11`, already there,
so the **spindle is free**. Four times de Grey's coupling for one generator and
not one extra point. Built over `Q(sqrt3, sqrt5, sqrt7, sqrt11, sqrt17)` about
`G[0]`, the bite is `cos 7/10, sin sqrt(51)/10`, ring points and their images
come out at distance exactly one as they must, and one step gives 4741 points
with **72 antipodal pairs** against de Grey's 6.

None of them is forced yet, and every union so far is still 5-colourable. What
has changed is that the mechanism is now measured rather than guessed at, and the
quantity it turns on has a name and a lever.

## The gateway: a weaker property, and one call to test it

Everything above tests the **strong** hypothesis — a *named* pair, the same
colour in every proper colouring — because that is what the spindling lemma
consumes. De Grey's construction does not start there.

| stage | statement | where it holds |
|---|---|---|
| weak | in every 4-colouring of `Sa`, at least **one of three** antipodal pairs on the `D = 4` ring is monochromatic | `Sa` **alone** — no bite, no union |
| strong | the bite `rho_4` sharpens "one of three" to the named pair `(-2,0),(2,0)` | `Y = Sa u rho_4(Sa)` |
| — | spindle at squared distance 16 | `G` |

The weak stage costs **one SAT call**, because forbidding a pair from being
monochromatic is exactly adding the edge. So "some antipodal pair of this ring
is always monochromatic" is "the graph with all those antipodal edges added is
uncolourable" — one call for the whole ring, not one per pair. `Sa` carries it
on two rings: `D = 1` (fifteen pairs, spindle distance 4) and `D = 4` (three
pairs, spindle distance 16, de Grey's own).

Strong implies weak, so a graph failing the weak property cannot carry a forced
pair on that ring at all. That makes it the cheap gateway every scan here should
have started from — and it settles `G` in under a minute:

| | |
|---|---|
| centres scanned (every vertex of `G`) | 1581 |
| `(centre, ring)` candidates with ≥2 antipodal pairs | 1664 |
| of those, with a closable spindle to follow | 688 |
| **carrying the weak property at five colours** | **0** |
| cost | 55 seconds, complete |

This subsumes the negatives above rather than adding to them. The exhaustive
closable-pair census, the bitten unions, the thickened rings — all were hunting
the strong property, which cannot hold where the weak one does not. `G` is not
a graph whose bite can be sharpened; it is a graph with nothing to sharpen.

What it does not touch is other graphs. The weak property belongs to a graph,
and `G` is one graph.

## The by-distance gateway, and where G's edge is

Antipodality was de Grey's *symmetric* choice, not the lemma's requirement. The
weak property needs a set of non-adjacent pairs all at the **same distance**,
such that forbidding every one kills colourability — they share the distance, so
they share the spindle rotation's angle; only its centre moves from pair to
pair. Dropping antipodality widens the family from 119 antipodal pairs over 8
rings to 21344 pairs over 36 closable distance classes.

`Sa` carries it on three of its fourteen closable classes — `D = 4/9` (393
pairs), `D = 4` (273), `D = 16/9` (156) — and size is not what decides: those sit
5th, 6th and 9th of fourteen, while the four biggest classes all colour. De Grey
took `D = 4` and then only the three **antipodal** pairs out of its 273, the
tightest of the three statements. His lemma has no slack: drop any one of the
three and `Sa` colours again.

The same test on `G` at five colours is enormously more expensive, and the
expense is the measurement. `G` clears its four biggest classes in seconds each
and then stops dead on the fifth — which is also the *smallest* of the five:

| class | pairs forbidden | cost |
|---|---|---|
| `D = 1/3` | 6510 | instant |
| `D = 7/3` | 3648 | instant |
| `D = 3` | 3216 | instant |
| `D = 5/9` | 2448 | 20 s |
| **`D = 4/9`** | **1558** | **over an hour, on four solvers, unresolved** |

Balls about the hub locate it. Every one of them **colours**, so the full graph
almost certainly does too — what the curve says is where `G` stands:

| ball | cost |
|---|---|
| 1200 pts | 21 s |
| 1400 pts | 72 s |
| 1500 pts | 1279 s |
| 1540 pts | 4969 s |
| 1560 pts | 6893 s — with **1548 of the 1558** pairs forbidden, and it still colours |

> **Settled, and negative.** A calibrated TabuCol reached zero conflicts in
> **151 s** where the four CDCL solvers had run for over three hours between
> them, and the colouring was verified from scratch against the exact geometry
> rather than the search's own bookkeeping: 1581 of 1581 vertices, five colours,
> **0** of 7877 unit edges monochromatic, **0** of 1558 pairs at `4/9`
> monochromatic, and every edge and pair re-derived exactly. So `G` does **not**
> carry the weak property there. The same tool settled `Y`'s `4/9` — 577 s of
> cadical — in seconds. CDCL explodes on both sides of a phase transition;
> local search is asymmetric, landing on satisfiable instances and plateauing on
> unsatisfiable ones.

So the verdict is negative and the reading is not the verdict. `G` is nowhere
near the property on nine of its closable classes and right at the edge on one. That one is `D = 4/9`, which is **doubly usable with no adjunction at
all** — `4D - 1 = 7/9` wants `sqrt(7)` for the bite, `16D - 1 = 55/9` wants
`sqrt(55) = sqrt(5) sqrt(11)` for the spindle, both already in de Grey's field —
and it is one of the three classes `Sa` carries at four.

Solver difficulty is not a principled distance to the property, and is not
offered as one. It is a real asymmetry across classes of the same graph at the
same size, and it points at one class rather than the others.

## A correction worth its own section: the gap is 10.8, not 700

An earlier section compares `Sa`'s 1.45 spindles per point against `G`'s 0.002
5-critical subgraphs per point and calls the gap a factor of seven hundred.
Those are not comparable quantities. A spindle is 7 vertices and a 5-critical
subgraph is about 500, so "gadgets per point" measures different things on the
two sides. What a saturation argument needs is how much of the graph the gadgets
**cover** — gadget-vertex incidences per point:

| | incidences per point |
|---|---|
| `Sa`, 576 spindles × 7 / 397 | 10.16 |
| `Y`, 1152 × 7 / 791 | 10.19 |
| `G`, 2304 × 7 / 1581 | 10.20 |
| `G`, 3 five-critical × 500 / 1581 | **0.95** |

The gap is **10.8**, and `764 = 71.1 × 10.8` where `71.1 = 500/7` is the gadget
size ratio — which the section above already accounts for separately. Counting
it again inside the density comparison overstates the gap sixty-five fold.

What does **not** change is the conclusion drawn from it. Density is inherited,
never raised: 1.45, 1.46, 1.46 spindles per point across `Sa`, `Y`, `G`, and
4.972, 4.979, 4.982 edges per vertex, with both bites of `G` landing at 4.987 —
union and rotation preserve density to two parts in a thousand. Neither closes a
gap of 10.8 any more than one of 764. Only the size of the thing to be closed
changes, and it changes by a lot.

## What each operation can and cannot do

Three moves are used throughout: **bite** (union with one rotated copy at the
angle that makes a ring touch its image), **thicken** (iterate the bite), and
**close** (the twelve-element dihedral closure about a centre). Their effect on
edge density separates cleanly, and sharply:

| | points | edges | per vertex |
|---|---|---|---|
| `Sa` | 397 | 1974 | 4.972 |
| `Y = Sa u rho_4(Sa)` | 791 | 3938 | 4.979 |
| `G` | 1581 | 7877 | 4.982 |
| `G` bitten at `D = 4`, both ways | 3953 | 19715 | 4.987 |
| `G` bitten at `D = 4/9`, both ways | 4741 | 23643 | 4.987 |
| `G` bitten at `D = 5/3` (needs `sqrt17`) | 4741 | 23727 | 5.005 |
| `G` bitten at `5/3`, `1/3` and `4` at once | 8693 | 43443 | 4.997 |
| `G` with the ring thickened, `m = 9` | 22929 | 114419 | 4.990 |
| `G` bitten at `D = 5/3`, `m = 4` | 14221 | 71277 | 5.012 |
| `G` closed about the origin, then bitten | 37932 | 189114 | 4.986 |
| `G` closed about its hub | 11047 | 59919 | **5.424** |
| `G*` about `(-2,0)` ∪ `rho_16(G*)` | 27673 | 157140 | **5.678** |

Bites and thickenings land between 4.98 and 5.01 without exception — twelve
thousand points added at `m = 9` and the density moves by eight parts in ten
thousand. Only the dihedral closure raises it at all, and by fourteen per cent.

The sharper point is that density is not the discriminator anyway. `Sa` sits at
4.972 and **carries** the weak property at four colours; `G` sits at 4.982 and
does not at five. What separates them is 5-critical coverage — 10.16
gadget-vertex incidences per point against 0.95 — and no operation available
here touches that.

Which gives the structural conclusion these measurements converge on: **the
bite sharpens a weak property into a named pair, it does not create one.** `Sa`
carries it alone and `Y` names it. `G` lacks it, and every union, thickening and
closure of `G` lacks it too. So the target is not a bigger union of `G`. It is a
five-chromatic graph carrying the weak property *on its own* — and nothing in
this repository produces one.

## `D = 4/9` is this family's distance, at four colours and at five

Sorting the closable classes by how the weak-property call behaves separates one
of them from all the rest — and the same one every time:

| graph | colours | class | verdict |
|---|---|---|---|
| `Sa` | 4 | `4/9`, 393 pairs | **does not colour** — carries it, 8 s |
| `Sa u Sb` | 4 | `4/9`, 786 pairs | **does not colour** — carries it, 8 s |
| `Y` | 4 | `4/9`, 779 pairs | **does not colour** — carries it, 8 s |
| `Sa` | 5 | `4/9`, 393 pairs | colours, in 10 s — the other thirteen classes take none |
| `Sb` | 5 | `4/9` | the same |
| `G` | 5 | `4/9`, 1558 pairs | over an hour against four solvers — the only one of thirty-six to resist |

`Y` at five is the same story one size up: 0 of its 23 closable classes carry
the property, `4/9` takes **577 s**, the next slowest (`5/9`) takes 10, and the
rest take none. The dihedral closure about the hub — 11047 points, the densest
object here — clears all 34 of its small and middle classes in five seconds or
less and then takes **372 s** on `16/9`.

And `build_Y` deletes exactly two points from `Sa u Sb`: `(1/3, 0)` and
`(-1/3, 0)`, whose squared distance is `4/9`. They are the antipodal pair of the
`D = 1/9` ring about the origin. Whether that is *why* he deleted them is his
business; what is measurable is that it costs nothing — `Y` still carries the
property on that class afterwards, with 779 pairs instead of 786.

> **Corrected.** An earlier reading of this listed three carrying classes and
> called their distances an arithmetic progression of step `2/3`. There are
> **four**, and the fourth breaks it. The complete list for `Sa` at four
> colours:
>
> | class | pairs | distance |
> |---|---|---|
> | `D = 4/9` | 393 | `2/3` |
> | `D = 4` | 273 | `2` |
> | `D = 16/9` | 156 | `4/3` |
> | `D = 16` | **3** | `4` |
>
> The fourth is de Grey's own — three pairs, which are exactly the antipodal
> pairs of the `D = 4` ring — and it is the *smallest* carrying class of the
> four, which is why it is the one worth building on. The distances are `2/3`
> times `1, 2, 3, 6`, not an arithmetic progression.

Solver time is not a metric and is not offered as one. What is stated is that
one class behaves unlike the other thirteen, or thirty-five, on five different
graphs — and that it is the class that carries the property at four colours.

## The family is empty at five colours, and the last heuristic goes with it

`Sa` carries the weak property at four colours on four closable classes —
`4/9`, `16/9`, `4`, `16`. At five it carries **none of them, singly or
together**: glucose found a 5-colouring of `Sa` avoiding all four at once, in
850 s, with the colour symmetry broken 60-fold by a triangle. The two-class
statement needs no run of its own — `{4/9, 16/9}` is a subset of the four, so a
colouring avoiding the larger set avoids the smaller.

That settles the whole family at five colours:

| | |
|---|---|
| `Sa` | 0 of 14 classes, and 0 for all four together |
| `Sb` | 0 of 14 |
| `Y` | 0 of 23 |
| `G` | 0 of 1664 `(centre, ring)` candidates; class `4/9` satisfiable |
| `G` closed about its hub | 0 of the 35 classes reached |

> **Retired.** Sixty-seven runs of the calibrated TabuCol on `Sa` with
> `{4/9, 16/9}` — sixty at 600k moves and seven at three million — never reached
> zero, and touched **one** conflict twenty-four times. Against a
> known-unsatisfiable calibration that plateaus at 37, that reads as barely
> unsatisfiable. It was a hard **satisfiable** instance.
>
> The same thing had already happened on `G`'s class `4/9`: three hours of CDCL,
> a TabuCol plateau at seven, answer SAT. Twice is a pattern. **A local search
> that does not land is not evidence of anything** — landing proves
> satisfiability, and nothing else proves anything. Every reading here was
> hedged as evidence rather than result, which was the right hedge; the hedge is
> now the finding.

What survives is the structural account, which never rested on a heuristic: the
bite sharpens a weak property into a named pair rather than creating one, `Sa`
carries one at four and `G` carries none at five, and no union, thickening or
closure of `G` changes that.

## Leaving the family: two-distance lattices, and why they fail

Everything above descends from one seed. `S` gives `Sa` gives `Y` gives `G`, and
the closures, bites and thickenings of `G` are still `G`. The family carries the
weak property at four colours and nothing at five, and the bite cannot create
one — so the search has to leave the family, not grow it.

The mechanism does not require the family. The weak property is exactly "the
graph on this point set with **both** distance 1 and distance `d` joined is not
`k`-colourable", and the point set is free. Single-distance lattices were ruled
out here earlier and correctly — they are always bipartite — but that argument
says nothing about two distances, where the parity classes interleave and the
bipartition dies.

Forty-five instances: triangular patches of 127, 301 and 517 points with second
distance squared in `{3, 4, 7, 9, 16, 19, 25, 37}`, square patches of 113, 253
and 441 with `{2, 4, 9, 16, 25, 34, 37}`, every second distance closable over de
Grey's own field. **Every one 5-colourable, every one in under a second.**

The reason is structural: a two-distance lattice graph is a **Cayley graph of
`Z^2`**. Both edge sets are translation-invariant, so a periodic colouring by
cosets of a sublattice avoiding both generator sets works, and five colours
leave far too much room. Homogeneity is exactly what makes them easy.

Which says where the structure has to come from. `Sa` is inhomogeneous: it is a
dihedral closure under a rotation of **infinite order**, so its points sit at
many scales — radii `1`, `1/3`, `5/9`, `4/3`, `5/3` — and no translation
preserves it. A lattice has one scale and order-six rotations.

## Sumsets of unit vectors: the first lever that moves density

Density is what the structural account says matters, and nothing in the family
moves it — `Sa`, `Y` and `G` all sit at 4.98 edges per vertex, and bites,
thickenings and closures leave it there. The bitten lattices came out at 2.5 to
3.1, which is why they coloured instantly. So build for density directly.

Take unit vectors `v_1 … v_m` of the field and form every integer combination
`Σ a_i v_i` with `|a_i| ≤ c` inside a radius. Each point has an edge to every
point differing by one generator, so the degree is `2m` before any coincidence,
and every algebraic relation between the generators folds the set onto itself
and adds more. Generic generators give a hypercube, which is bipartite; the
generators used here are `rho_D` for `D = 2, 3, 4, 7, 9, 14, 16`, all of
**infinite order**, so the point set keeps the many scales the lattices lacked.

| generators | points | edges per vertex |
|---|---|---|
| `1, w` | 49 | 2.45 |
| `1, w, r4` | 323 | 3.84 |
| `1, w, r7` | 323 | 4.43 |
| `1, w, r4, r7` | 593 | 4.72 |
| `1, w, r3, r4, r7` | 2819 | 5.47 |
| `1, w, r2, r3, r4, r7` | 13483 | 6.20 |
| `1, w, r3, c3, r4, c4` | 13639 | 6.25 |
| `1, w, r3, r4, r7, r9` | 13505 | 6.37 |
| **`1, w, r3, r4, c4, r7`** | **13579** | **6.59** |

against 4.97 for `Sa`, 4.98 for `Y` and `G`, 5.42 for the densest dihedral
closure and 5.68 for `G*` union its spindle. Five generators already beat
everything in the family, and the trend has not turned over.

Every one of them is 5-colourable, so this is a **lever, not a result**. What it
is, is the first lever in this work that moves the quantity the structural
account points at, rather than the size.

## Corrected: density was not the missing ingredient

The sumset programme above rests on an inference, and the inference is wrong.
The observation was real — `Sa` and `G` both sit at 4.98 edges per vertex and no
operation in the family moves it. The step from there to *build for density* is
what fails, and there was already a result in this repository cutting against
it: **single-distance lattices are bipartite**. The densest unit-distance graphs
known are lattice-like, and lattice-like is 2-chromatic, so pushing density
pushes toward the achromatic end.

Measured, with chromatic numbers computed by SAT:

| edges per vertex | χ | graph |
|---|---|---|
| **5.49** | **3** | walk `rho_4 e≤2`, 7000 points |
| 4.98 | 4 | `Y`, 791 |
| 4.97 | 4 | `Sa`, 397 |
| 4.91 | 4 | walk `rho_3, rho_4`, 7000 |
| 3.57 | 4 | walk `rho_3, rho_4, rho_7`, 7000 |
| 2.84 | 3 | triangular lattice, 517 |

The **densest** graph built here, at seven thousand points, is **3-chromatic** —
below `Sa`, which reaches four with 397 points and less density. Density and
chromatic number are decoupled, and the densest entry is nearly the least
chromatic.

The synthesis meant to rescue it fails too. Closing a dense sumset patch under
the dihedral group — density from one direction, inhomogeneity from the other,
which is exactly what `Sa` is with a 39-point seed — gives 499, 1339 and 2587
points at 4.32 to 4.56 per vertex, and **all three are 4-colourable**. A denser
seed than de Grey's produces a *less* chromatic closure.

So what `Sa` is doing is not density. It is the **seed**: de Grey's 39 points are
chosen, and choosing a seed for density makes the closure worse. That is the
honest residue of this stretch — the measurements stand, the framing does not.

## The seed can be improved, and it buys nothing at five

Greedy growth from `Sa`, keeping the D6 symmetry, runs 397 points at 4.97 edges
per vertex out to **853 at 6.77** — the densest symmetric graph here, past the
whole family at 4.98 and past its densest dihedral closure at 5.42 — with χ
staying at 4 throughout. Density alone has already been shown not to matter, so
the question is what growth does to the **weak property**, and either answer was
worth having: destroying it would have said the seed's power is fragile and
hand-chosen.

It does not destroy it. The grown seed at 541 points carries the property at
four colours on **five** closable classes where `Sa` carries four:

| class | pairs | |
|---|---|---|
| `D = 16` | **3** | de Grey's own, the tightest statement — **unchanged** |
| `D = 20/3` | 102 | **new** — `Sa` does not carry this class |
| `D = 16/9` | 228 | |
| `D = 4/9` | 513 | |
| `D = 4` | 699 | |

So a constructed seed beats a hand-chosen one, keeping everything `Sa` has
including the three-pair statement de Grey built on. That is the first
construction here to improve the **seed** rather than rearrange what the seed
produces.

**And it buys nothing at five.** Measured two independent ways: CDCL finds 0 of
the 10 smallest closable classes carrying the property, and the calibrated
TabuCol **lands** on seven of the fourteen classes in under a second each —
landing proves colourable, which is the one direction local search can prove.
`Sa` carries nothing at five and neither does the grown seed. The bitten grown
seed (`rho_4`, 1081 points, 6390 edges) is 4-colourable too.

Which decouples the two levels. The seed can be improved at four colours,
measurably, while keeping de Grey's own statement intact — and whatever the
barrier at five is, it is **not** a deficiency of the seed that better
seed-building fixes.

## Every neighbourhood is bipartite, which bounds the single-point attack

The sharpest question about a new point is exact: `G + p` is not 5-colourable
precisely when, in **every** proper 5-colouring of `G`, the neighbours of `p`
already use all five colours. Colour symmetry collapses it to one SAT call with
assumptions — if any colour is free on `N(p)`, colour 0 is free in some
colouring.

Asked exhaustively rather than by sampling — a point with `k` neighbours is the
intersection of `C(k,2)` pairs of unit circles, so counting multiplicities finds
the high-concurrence points that random pair-sampling throws away — `G` has
34424 distinct new intersection points, the largest neighbourhood is **13**, and
every one is placeable.

> **Caught.** The first run reported a 60-neighbour point. Vertices *already in
> the graph* appear as intersections of their own neighbours, and `G`'s hub has
> degree 60, so it is the intersection of `C(60,2) = 1770` pairs. Such a point is
> trivially placeable — its own colour is free — and is not a candidate at all.

Graded rather than yes/no, it is far worse than "no". The minimum, over proper
5-colourings, of the number of colours on `N(p)`:

| | |
|---|---|
| `G`, 400 top candidates | **all minimum 2** |
| `Y`, 400 | all minimum 2 |
| `Sa`, 400 | six at 1, the rest at 2 |

including all twenty-four candidates with thirteen neighbours. A blocked point is
not one colour away. It is **three**.

**And the reason is a theorem.** `N(p)` lies on the unit circle about `p`, and
two of its points are adjacent exactly when they subtend 60°. A cycle there is a
sequence of ±60° steps returning to its start, so with `a` steps of `+60` and `b`
of `−60` it needs `60(a − b) ≡ 0 (mod 360)`, that is `6 | (a − b)`. Since `a + b`
shares parity with `a − b`, the cycle length is **even**. No triangles, no odd
cycles:

> **The neighbourhood of any point in a planar unit-distance graph is bipartite**,
> so `χ(N(p)) = 2` for every `p`, always.

That is what the measurement sees. To block `p`, the ambient graph must force
five colours onto a set that is 2-chromatic on its own — and the ceiling of
thirteen was never the binding constraint, since a five-point neighbourhood
forced rainbow would win just as well, and nothing here is forced past two.

> **Refined.** "The forcing is global with no local witness" is true of `G` at
> five and **wrong in general**. At four colours, `Sa` has 187 of its 397
> vertices forced to **3 of 4** — the hub included — against `G`'s 1581 forced
> to 2 of 5:
>
> | | forced | available | ratio |
> |---|---|---|---|
> | `Sa` at four | **3** (187 vertices) | 4 | 0.75 |
> | `G` at five | 2 (all 1581) | 5 | 0.40 |
>
> So the lens was never useless: it discriminates sharply between the level
> where the mechanism works and the level where it does not. `Sa` is one colour
> from rainbow at nearly half its vertices; `G` is three colours away at all of
> them. The bipartite theorem is untouched — `χ(N(p)) = 2` always, and what
> varies is how many colours the *ambient* graph forces onto it. And it agrees
> with the class count from the other side: 1 class and 3 pairs at four, 5
> classes and 229 pairs at five.

## G does carry a weak property at five colours — over five distances

Single classes were tested and all of them colour. `Sa`'s four carrying classes
were tested together and they colour too. The **graded** question was never
asked of `G`: forbid its closable distance classes *cumulatively* and count how
many it takes. Twenty-seven, added smallest first. Minimised by dropping the
largest first and keeping every drop that still fails to colour, twenty-seven
comes down to **five**, and they are irreducible:

| class | pairs |
|---|---|
| `D = 15/16` | **1** |
| `D = 16` | 12 |
| `D = 17/2` | 24 |
| `D = 9` | 48 |
| `D = 7` | 144 |
| | **229** |

> **In every proper 5-colouring of `G`, at least one of those 229 pairs is
> monochromatic.**

That is the first positive statement about `G` at five colours here, and it is
not a density artefact: 229 pairs is **2.9%** of `G`'s 7877 edges, and the mean
degree moves from 10.0 to 10.3.

Verified rather than reported. Three solvers — cadical, glucose, minisat — all
return UNSAT on the 229-pair formula. Each of the five classes, dropped in turn,
lets the graph colour again, so every one is needed; `D = 15/16` contributes a
**single pair** and is still necessary. All 229 distances were re-derived from
the exact coordinates and all five are closable, so the statement is about the
plane and not about an indexing slip.

What it is **not** is de Grey's hypothesis. His is **one** distance and **three**
pairs, which two rotated copies consume. Five distances and 229 pairs would need
a multispindle over five rotation angles and 229 centres, and nothing here builds
one. But the gap between the levels finally has a figure attached:

| | classes | pairs |
|---|---|---|
| `Sa` at four | 1 | 3 |
| `G` at five | 5 | 229 |

## A spindle that survives a disjunction — and its ceiling

The ordinary spindle needs a *named* forced pair. Every disjunction found here
refuses it, because each pair carries its own centre of rotation and one
rotation cannot serve them all. Making the pairs **share an endpoint** removes
that objection: a hub `u`, a ring about it, and a set `W` on that ring with `u`
monochromatic with *some* point of `W` in every proper `k`-colouring. The
rotation about `u` fixes `u`, so every rotated copy repeats the disjunction
about the same hub over a shifted `W`, and the colour class of `u` must hold an
**independent transversal** inside one circle.

Write ring points as exponents of the rotation; two are at unit distance
exactly when their exponents differ by one. For `W = {0, −2}` and three copies:

    a0 = 0   ->  a1 in {1, -1}, both one away.            dead
    a0 = -2  ->  a1 = 1  ->  a2 in {2, 0}, both one away.  dead

Exhaustive search settles the general case: the stack closes **iff the
separation `m` is even**, and then at exactly `m + 1` copies. The hand argument
had claimed only `m = 2`; it checked consecutive copies and missed that the
non-consecutive constraints bite as well.

The separation is a distance, and rational for every `m` — carrying the chord
recurrence as a rational pair keeps it exact, since one of the two parts always
vanishes. So the hypothesis is searchable. Searched, and absent: Sa at four and
`G` at five offer 1962 and 7800 candidates and not one carries it, and widening
`m` from 2 to {2,4,6,8} added **no candidate at all** — the only chords either
graph realises belong to the ring `D = 1/3`, whose rotation has order six so
that its two-, four- and eight-step chords collapse onto the single value one.

And the ceiling is hard. Over every shape inside a window of thirteen exponents
and up to twenty-six copies — 66 shapes of width three, 220 of width four —
**not one closes**. Only widths one and two do, and width two is barely weaker
than the forced pair it was meant to replace.

## de Grey's ring lemma is a palette cap, not an antipodal pair

The six points of Sa's `D = 4` ring carry no edges among themselves — adjacent
ones are two apart, antipodal ones four — so all 187 partitions of six things
into at most four blocks are a priori available. Forcing the ring to each in
turn says exactly what Sa claims, with no paraphrase in the way:

| | patterns available | surviving | colours used |
|---|---|---|---|
| `k = 4` | 187 | **10** | one 1-block, nine 2-block |
| `k = 5` | 202 | **202** | up to and including all five |

So at four colours the ring takes **at most two colours**, and in every
two-block pattern the minority class is a pair at chord 2 or chord 4 — never
one of the six at chord 2√3. "Some antipodal pair is monochromatic" is a
corollary, and a much weaker one.

That explains how the bite works on so little contact. `Y` is Sa with one
rotated copy, and the two share **one vertex and exactly six edges** — the
matching that carries each ring point to its image, which the rotation places
at distance one. Thirteen stacked copies share 72. Only a statement as strong
as the cap survives that little contact.

## The cap is the design target, and nothing has it at five

The cap screens in one SAT call: can the ring show all `k` colours at once?
Swept over every centre and ring of `G` at five — 3943 rings of six points or
more — 1557 came back capped, and **every one of them is a unit ring capped at
4**. That is not rigidity. A neighbourhood showing all five colours would leave
its centre uncolourable, so "the unit ring is capped at `k − 1`" is nothing but
the statement that the graph colours. The degree-60 hub is capped for that
reason and no other; no ring at any other distance is capped at all.

Beside it, two more censuses, both empty:

| | result |
|---|---|
| forced-same pairs | 0 of 21344 closable non-edge pairs |
| forced-**different** pairs | 0 of 39923 non-adjacent pairs at `d² < 4` |
| apex centres | 0 — no neighbourhood forces five colours |

`G` has no rigidity of any kind at five colours.

Thickening does not help, and the reason is structural rather than empirical.
Rotations about the origin commute with the sixty-degree rotation, so every
image `ρᵗ(Sa)` is dihedrally symmetric and the stack keeps the whole structure
while the ring grows six points a level. At four colours `Sa` alone already
carries the gateway — the calibration reproduces de Grey exactly. At five it
fails at every certified level, and it must: ring points are adjacent only
between consecutive levels at the same hexagon position, so the ring plus its
antipodal pairs is **three disjoint ladders**, bipartite at any thickness.

> **A bug worth stating.** Each bite multiplies the shared denominator by
> eight, so thirteen of them push it past `8¹³` and the int64 squared form
> **wraps silently**. `fast_edges_complete` returned a graph with *no edges at
> all* and the sweep went on reporting "colourable, gateway fails" for three
> more levels — true of the empty graph and vacuous about the real one.
> `IntBasis.overflow_headroom` existed for exactly this and no script here was
> calling it. It is conservative, so it certifies rather than detects: levels 0
> through 8 are certified and the rest are not reported.


## The bite, derived by hand

The census taken on the ring alone gives "at most two colours". Taken on the
**centre and the ring together** it gives much more: at four colours **ten of
715** patterns survive, the seven points take at most two colours between
them, and the centre is **never alone**. Writing `A` for the ring points that
share the centre's colour, the ten sort into three shapes:

| shape of `A` | how many |
|---|---|
| all six ring points | 1 |
| the complement of an **adjacent** ring pair | 6 |
| an **antipodal** pair | 3 |

The bite fixes the centre and adds six edges, `h_j — ρ(h_j)`. So a 4-colouring
of `Sa ∪ ρ(Sa)` picks one pattern per copy, the two agree on the centre's
colour, and corresponding ring points must differ — which says exactly that
`A` and `B` are **disjoint**. That single condition does all the work:

    A = all six                 ->  B empty                       impossible
    A = complement of {j, j+1}  ->  B inside an adjacent pair      impossible
    A = antipodal {j, j+3}      ->  B = {j+1,j+4} or {j+2,j+5}     the only case

**Six of a hundred** shape pairs survive, every one of the last kind. And in
that case the remaining four ring points all carry the second colour, so the
other two antipodal pairs are monochromatic as well — **all three are**.

That is de Grey's forced pair, and naming one of them is a convenience rather
than a fact about the union: rotating by sixty degrees carries `Sa ∪ ρ(Sa)` to
itself and permutes the three pairs cyclically, so no single pair can be
singled out, and none needs to be.

At five colours the same census returns **855 of 855**. There is nothing to
eliminate, so the derivation has no input — which restates the target
exactly: *a graph whose joint centre-and-ring census at five colours is small,
with shapes closed under complement the way these are.*


## The pruning costs two of the three pairs, and the bite is a one-off

`Y` is `Sa ∪ ρ(Sa)` **less** the two vertices `(±1/3, 0)`. Removing vertices
can only *add* surviving patterns, so `Y` is strictly weaker than the union it
comes from — and the census says by exactly how much. Numbering the centre 0
and the ring by angle, so the antipodal pairs are `(1,4)`, `(2,5)`, `(3,6)`:

| | patterns | pairs forced | centre alone |
|---|---|---|---|
| `Sa ∪ ρ(Sa)`, 793 points | **3** | **all three** | 0 |
| `Y`, 791 points | 7 | one, namely `(3,6)` | 4 |

The three the union keeps are precisely those where the centre sits beside an
antipodal pair — exactly what the hand derivation predicts, since `A` and `B`
must be disjoint *and non-empty*. The four `Y` gains all have the centre
alone, and each loses one of the other two pairs. Confirmed both ways: seven
SAT calls on the union, and an `UNSAT` proof per pair.

So the pruning is a saving of two vertices that costs two thirds of the
conclusion. For a write-up that needs one forced pair, de Grey's choice is
right; for a search, the unpruned union is the stronger object.

And biting again buys nothing. The census tightens *across* the first bite —
`Sa` 10 of 715, `Y` 7 — which invites the obvious question, and seven SAT
calls answer it, because survivors only ever shrink. Biting `Y` takes it to
1187 points and the ring from twelve to eighteen, and **all seven patterns
survive**. The chain has exactly the levels de Grey used.


## There is no gradient

Every proxy built here reads nothing at five colours, in every graph, at every
size. The natural reading is that the graphs are far away and a better search
would close the distance. Peeling `Sa` and censusing as it shrinks says
otherwise.

| points | edges | `k = 4` | `k = 5` |
|---:|---:|---:|---:|
| 7 | 0 | 715 of 715 | 855 of 855 |
| 107 | 143 | 715 | 855 |
| 207 | 537 | 715 | 855 |
| 307 | 1145 | 715 | 855 |
| 347 | 1445 | **577** | 855 |
| 397 | 1974 | **10** | 855 |

At four colours the census sits at the **ceiling** until 307 points — 77 % of
`Sa` — and then falls off a cliff in the last ninety vertices. Nothing in the
first three hundred points hints at what the last ninety do. The same vertices
censused at five never leave the ceiling at all.

So a reading of 855 carries no information about distance. It is what an
incomplete object reads, and an object *one orbit short of complete* reads it
too — which is what orbit-irreducibility says from the other side: all 39 of
`Sa`'s dihedral orbits are needed, and none can go.

The consequence for method is sharp. Every search strategy that optimises a
proxy — climb the agreement, thicken the ring, buy contact, pack gadgets —
assumes the proxy improves as the object improves. **It does not.** There is
nothing to climb until the object is essentially complete, and by then there is
no climb left to do.

And it is not simply that four colours are scarce only near the end. Walking
the same peel and asking for the chromatic number refutes that: `χ` reaches
**4 at 207 points** and the census does not move for another 140 vertices.

| points | `χ` | census at four |
|---:|---:|---:|
| 157 | 3 | 715 of 715 |
| **207** | **4** | 715 |
| 307 | 4 | 715 |
| 347 | 4 | **577** |
| 397 | 4 | **10** |

Being `k`-chromatic is necessary for rigidity at `k` and nowhere near
sufficient — a factor of about **1.9** in size separates the two, and
everything in that gap is structure the chromatic number does not see.

Naming that structure is worth more than another search, and it is measurable
on the same peel. A Moser spindle is assembled from rhombi — two points at
squared distance 3 with two common unit neighbours — so rhombus memberships per
point count the raw material:

| points | edges/v | rhombi | memberships | `χ` | census |
|---:|---:|---:|---:|---:|---:|
| 157 | 1.83 | 4 | 0.10 | 3 | 715 |
| **207** | 2.59 | 29 | **0.56** | **4** | 715 |
| 307 | 3.73 | 136 | 1.77 | 4 | 715 |
| 347 | 4.16 | 214 | **2.47** | 4 | **577** |
| 397 | 4.97 | 444 | **4.47** | 4 | **10** |

Across the gap density rises by **×1.9** and saturation by **×8**. Saturation
is what moves, and it moves with a threshold: rigidity begins near 2.5
memberships per point and collapses near 4.5.

`G`'s five-colour saturation is at most **0.001** gadgets per point, measured
independently. Against a threshold of 2.5–4.5 that is a shortfall of **two to
four thousand** — not the factor of 1400 estimated earlier from gadget sizes
alone, and now measured on both sides rather than argued from one.

And it predicts, which is what makes it a criterion. At 207 points a *random*
subset never leaves the ceiling; the same number of points chosen greedily for
rhombus membership reads **341 of 715**:

| points | random: sat / census | chosen: sat / census |
|---:|---:|---:|
| 207 | 0.56 / **715** | 3.88 / **341** |
| 257 | 1.01 / 715 | 4.81 / 259 |
| 307 | 1.77 / **715** | 4.38 / **245** |
| 347 | 2.47 / 577 | 4.55 / 174 |
| 397 | 4.47 / 10 | 4.47 / 10 |

This is the first design variable in the whole of this work that moves the
quantity of interest at all — density does not, size does not, symmetry does
not, contact does not. It is also **not sufficient**, and the table says so: at
257 points the chosen subset has *higher* saturation than complete `Sa` and a
census of 259 rather than 10. Saturation carries the census most of the way
down; the collapse still needs the complete object.

> **Corrected, by the next measurement.** Read as a statement about the
> *chromatic number*, that is false, and two things say so. First, de Grey's
> own chain has **identical local statistics** throughout — `Sa`, `Y` and `G`
> all sit at 4.98 edges/point, 4.47 rhombus memberships and 0.57 spindles per
> point, to two decimals — while `χ` goes 4, 4, **5**. Y and G are unions of
> rotated copies joined by six edges and a spindle, so nothing local changes
> and the whole gain is global. Second, growing *for* saturation drives it far
> past the family's and buys nothing: starting from `Sa` and adding the points
> that complete the most rhombi reaches **1397 points at 13.65 memberships**,
> three times `G`'s, and it is 4-colourable at every one of twenty-five steps. So saturation
> tracks the census *within* a design at fixed `k`, and predicts which subset
> of a given graph is rigid. It does not predict `χ`.

> **Corrected: the spindle count was counting hinges.** `count_spindles` checks
> three distances — `|a−d|² = |a−g|² = 3`, `|d−g|² = 1` — which is the *hinge*,
> three of a Moser spindle's seven vertices, and never that either rhombus is
> present. Requiring both rhombi and seven distinct vertices:
>
> | | hinge triples | true spindles |
> |---|---|---|
> | `Sa` | 576 (1.45/pt) | **228 (0.57/pt)** |
> | `Y` | 1152 (1.46/pt) | **452 (0.57/pt)** |
> | `G` | 2304 (1.46/pt) | **904 (0.57/pt)** |
>
> Sixty per cent of what was counted is not a spindle. The qualitative account
> survives — the triangular lattice has none by either count — but every figure
> scaled from 1.45 per point is 2.5 times too generous. That is
what `G`'s readings mean: 5-chromatic puts it at the analogue of 207 points,
not 397, and the 13 356-point unions of translates are *wide* rather than
*tight*, which is the same place.


## What the object would have to be, and how big

With no gradient to climb, searching *towards* the object is not a strategy:
it has to be built complete and tested once. That is what de Grey did, and the
shape of the design is now clear enough to scale.

The pattern is one of ratios. His construction rests on a graph whose census
falls — `Sa`, 397 points — and what makes it fall is saturation with the gadget
one level down, the **Moser spindle**, which has seven points: 576 of them
inside `Sa`, 1.45 per point. Carrier over gadget is `397/7 ≈ 57`.

One level up the gadget is a 5-chromatic unit-distance graph. The smallest
known has **509** vertices; `G` has 1581. At the same ratio:

| gadget | carrier | SAT variables |
|---|---|---|
| 509 (smallest known) | ≈ 29 000 points | ≈ 145 000 |
| 1581 (`G`) | ≈ 90 000 points | ≈ 450 000 |

The lower figure sits at the edge of what a modern solver settles; the upper is
past it. But neither can be attempted, because a graph of that size chosen
*without* a design simply colours — and nothing here gives the seed.

So the bottleneck is not solver time and not the size of the search space. It
is that the five-colour gadget is seventy times larger than the three-colour
one while the construction's ratio stays fixed.


## The global quantity is redundancy

The chain's local statistics do not move, so the gain is global. Asking each
graph at its **own** number of colours says which global quantity it is —
criticality is only meaningful at `k = χ − 1`, the colour relation only at
`k = χ`, and asking either at the wrong `k` measures nothing. (The first
attempt did exactly that: it asked criticality at `k = 4` on `Sa`, which *is*
4-colourable, and reported 60 of 60 essential for the empty reason.)

| | vertices essential at `k = χ − 1` |
|---|---|
| `Sa` (χ=4) | **0** of 60 — and *provably* zero |
| `Y` (χ=4) | **0** of 60 — and provably zero |
| `G` (χ=5) | **42** of 60, measured exactly |

`Sa`'s zero needs no budget and no sampling. It carries 228 Moser spindles and
its busiest vertex lies in only **72** of them, so deleting any single vertex
leaves at least 156 intact — and a graph containing a spindle is 4-chromatic.
`Y` likewise: 452 spindles, busiest vertex in 144, at least 308 survive.

So the two ends of the chain are opposites. `Sa` and `Y` are `k`-chromatic with
**maximal redundancy** — no vertex matters, because the property is carried
hundreds of times over. `G` is `k`-chromatic with **none** — the property is
carried once, by a 5-critical subgraph spanning most of the graph.

That is where rigidity comes from, and it is neither density nor saturation:
many *independent* `k`-chromatic subgraphs each constrain a colouring and the
constraints accumulate into a census of ten. `G`'s five-chromaticity is used up
exactly once, in being five-chromatic at all, and nothing is left over.

> **Refined, again by the next thing checked.** Redundancy is not sufficient
> either. The packed union of ten overlapping copies of `G` — 13 356 points —
> is redundantly 5-chromatic by exactly this definition: removing any vertex
> leaves at least seven copies untouched, so **no vertex is essential**. Its
> census is **855 of 855**. Redundant and entirely loose.
>
> And there is a measure that makes the gap look small and is wrong:
>
> | | gadgets per point | incidences per point |
> |---|---|---|
> | `Sa` at four | **0.57** | 4.02 |
> | `G` at five | **0.00063** | 0.63 |
> | ten copies of `G` | **0.00075** | 0.75 |
>
> By incidences the shortfall is a factor of six; by gadget **count** it is a
> factor of nine hundred. The count is the one that matters — each gadget
> imposes one constraint whatever its size, so a single critical subgraph
> spanning every vertex scores high on incidences and constrains nothing beyond
> making the graph `k`-chromatic. Counting incidences would have turned 900 into
> 6 and made the problem look nearly solved.

> **Withdrawn, immediately.** Packing density looked like an independent
> confirmation of the size estimate: `Sa` holds 228 spindles of seven vertices
> in 397 points — four incidences per point — so the same packing with
> 509-vertex gadgets needs `228 × 509 / 4 ≈ 29 000`, agreeing with
> `397/7 × 509`. It is not independent. `228 × 509 / (228 × 7 / 397)`
> simplifies to `509 × 397 / 7`; the spindle count cancels. One identity
> written twice, and the agreement was guaranteed.


## The obstruction, stated exactly

Rigidity is not density, not saturation, not redundancy. What is left is the
**number** of independent critical subgraphs per point — each imposing one
constraint on a colouring whatever its size. Along the census curve:

| points | spindles | per point | census at four |
|---:|---:|---:|---:|
| 107 | 0 | 0.000 | 715 |
| 207 | 2 | 0.010 | 715 |
| 307 | 31 | 0.101 | 715 |
| 347 | 56 | **0.161** | **577** ← leaves the ceiling |
| 397 | 228 | **0.574** | **10** ← collapses |

Now the arithmetic that closes the account. A union of copies of one gadget has
gadget density **exactly `1 / (new points per copy)`** — `c` copies costing `p`
new points each occupy `c·p` points and contain `c` gadgets. That ratio is an
**invariant of the overlap** and does not depend on the number of copies at
all, which is why every "add more copies" experiment here moved nothing.

| | new points per copy | density |
|---|---:|---:|
| `Sa`'s spindles | **1.74** | 0.574 |
| `G` translated, measured | **1336** | 0.00075 |
| a 509-gadget at `Sa`'s overlap *fraction* | 126.6 | 0.0079 |

The third line is the one that hurts. Even reproducing `Sa`'s overlap
proportion exactly — three quarters of every gadget already present — a
509-vertex gadget costs 127 new points and lands **seventy times below the
threshold**, because density counts *gadgets* and a bigger gadget costs more
points for the same single constraint.

So the demand is this: to reach the threshold with a 509-vertex gadget, each
copy may contribute **at most six new points** — 98.8 % of every gadget must
already be in the graph. `G`'s translates contribute **1336**.

That demand rested on a choice no argument settles: does the threshold travel
in **gadgets** per point (0.161) or in vertex **incidences** per point (1.13)?
Carried to a 509-vertex gadget those differ by 143 — the first demanding 98.8 %
overlap, the second only `Sa`'s own 75 %. A third level decides it. At three
colours the critical gadget is the **triangle**, and a peeled lattice patch
gives:

| | gadgets/pt | incidences/pt | census |
|---|---:|---:|---|
| `k=3`, leaves the ceiling | **0.150** | 0.450 | 284 of 365 |
| `k=4`, leaves the ceiling | **0.161** | 1.13 | 577 of 715 |
| `k=3`, collapses | 1.092 | **3.277** | 1 of 365 |
| `k=4`, collapses | 0.574 | **4.02** | 10 of 715 |

The **onset** travels in gadget count — 0.150 against 0.161, seven per cent
apart, where the incidence reading differs by a factor of 2.5. The **collapse**
goes the other way. Both are reported; the onset is what decides whether
rigidity appears at all, and it is the harder verdict. So ≈ **0.155 critical
subgraphs per point**, which for a 509-vertex gadget means at most 6.5 new
points per copy and **98.7 % overlap** — now supported by two levels rather
than assumed from one.


## Rigidity is not local, and that retires the rest

The peel showed census and gadget density moving together, which invited the
reading that gadget density is what rigidity tracks — the last local quantity
standing after density, saturation and redundancy had each been ruled out. The
constructive test refutes it outright.

Growing `Sa` for rhombi raises the **spindle** count per point fourfold, from
0.574 to **2.309** at 997 points — four times the density at which `Sa`'s own
census collapsed. The census over the same growth:

| | points | spindles/pt | census |
|---|---:|---:|---:|
| `Sa` | 397 | 0.574 | **10 of 10** |
| step 4 | 557 | 1.413 | **10 of 10** |
| step 8 | 717 | 1.863 | **10 of 10** |
| step 11 | 837 | ≈2.0 | **10 of 10** |
| step 15 | 997 | **2.309** | — |

Not one pattern eliminated, at any step. Adding vertices can only *remove*
survivors, so ten of ten means the tightening is exactly zero.

The peel's correlation was not causal. Removing vertices destroys a graph and
everything falls together; it does not follow that raising one of the things
that fell will raise the others — and it does not.

What is left is the operation that *does* tighten: **the bite**, which takes
the census from ten to seven and, unpruned, to three — and which adds six edges
and one shared vertex, changing no local statistic at all. `Sa`, `Y` and `G`
agree to two decimals on every local quantity measured here while `χ` goes
4, 4, **5**.

So: **rigidity is a global property.** No local statistic predicts it, produces
it, or improves it, and the only levers that move it are the bite and the
spindle. Every constructive strategy attempted in this work optimised something
local — which is exactly why all of them read flat.


## The search over operations is closed, by a theorem

Rigidity is global, so the question becomes which global operations exist. That
turns out to be answerable, not merely searchable.

**The principle.** An operation can tighten the census of a set `S` only if it
maps `S` to itself — a matching that reaches outside `S` says nothing about
`S`'s own patterns. So the family to try is the **stabiliser** of whatever is
being constrained, and both stabilisers here are small enough to exhaust.

| constrained | stabiliser | tried | result |
|---|---|---|---|
| a ring about `c` | rotations about `c`, mirrors through `c` | 104 bites about the origin — **the complete family** | best census **3**, at `D = 4` alone |
| | (confirmation) bites about every other centre | 2440 | census 10, every one |
| | (confirmation) mirrors, up to 13 matched points vs the bite's 6 | 60 | census 10, every one |
| a pair `{u,v}` | half-turn about the midpoint, both axis mirrors | 81 pairs, whole stabiliser | **0 forced** |

**And the enumeration is complete by necessity, not by choice.** Beckman and
Quarles (1953): *every unit-distance preserving map of `ℝⁿ` into itself, `n ≥ 2`,
is an isometry.* So gluing a congruent copy of a unit-distance graph into the
plane has no choice about what it is. There is no exotic transformation waiting
to be found; "copy the graph and glue it on" is a family with exactly the
members above.

**Nor is the floor a property of the arithmetic.** The field decides which
rings are closable and hence which bites exist at all — and `Sa`'s points lie
in the base field, so the closure is the *same graph* in every field containing
it, with only the operations changing:

| field | closable rings (of 279) | bites | best census |
|---|---:|---:|---:|
| `ℚ(√3,√5,√7,√11)` | 52 | 104 | **3** |
| `ℚ(√2,√3,√5,√7,√11)` | 80 | 160 | **3** |
| `ℚ(√2,√3,√5,√7,√11,√13)` | 97 | 194 | **3** |

Ninety operations that did not exist in de Grey's own field, and not one beats
his `D = 4`.

**So the chain reaches the floor of its own family and the floor is three of
ten.** All 344 second bites of `Sa ∪ Sb` about the origin — where the knife
edge means the answer can only be 3 or 0 — come back 4-colourable. De Grey's
pruning to `Y` trades two of three forced pairs for two vertices; his spindle
converts the one that remains. Nothing goes further, and *nothing can*.

What this does **not** close is the other kind of construction: adding points
that are the image of nothing — the seed search. That is open, and its size is
measured: **one in 2³⁹** for a single level.

## Testing the universe instead of the seed

The seed search is the right target, but it was being asked the wrong way. The
cap is **monotone in both directions**: it survives adding vertices, since more
vertices means fewer colourings; and an *un*capped ring stays uncapped in every
subgraph that still contains it, since a colouring restricts. So for a ring of
at least `k` points, testing the **maximal** point set answers the question for
every subgraph containing that ring — and a universe that fails rules out its
entire subgraph lattice at once.

Built as richly as the arithmetic allows: every point a short unit walk reaches
using every unit direction the field offers, inside a disc.

| radius | directions | points | edges | rings | capped at 5 |
|---:|---:|---:|---:|---:|---:|
| 2.6 | 30 | 1 717 | 8 292 | 7 | **0** |
| 3.5 | 66 | 24 003 | 122 848 | 21 | **0** |
| 5.0 | 90 | **70 021** | **374 333** | 27 | **0** |

Seventy thousand points and three hundred and seventy thousand edges, swept in
**105 seconds**, because "not capped" is the satisfiable answer. That is by far
the largest object tested in this work, and its negative is not about it alone.

> **Corrected by its own calibration.** The *method* is sound; the *universe*
> is the wrong shape. Run at **four** colours — where a capped ring is known to
> exist, `Sa`'s `D = 4` being capped at two — the same 24 003-point universe
> returns **0 of 22**. An instrument that misses the known case says little
> about the unknown one.
>
> The reason is exactly what invalidated the first seed search, and should have
> been checked the same way: the universe is built by unit **walks**, reaching
> radii 0.027 and upward, while de Grey's points sit at 0.168, 0.264, 0.292,
> 0.333 — arising as **intersections of unit circles**, which no walk produces.
> Only **19 of `Sa`'s 397 points** lie in it.
>
> So the five-colour negative is true of every subgraph of a 70 021-point
> universe that keeps one of its rings — a wide claim about a large space — but
> it is **not** a claim about the space that matters, and calling it "a whole
> class of constructions" was wrong. The fix is to build the universe from
> unit-circle intersections instead.

**Rebuilt the right way, the instrument calibrates.** Points that carry caps
arise as *intersections* of unit circles about points already present — which
is exactly where de Grey's radii of 0.168 and 0.333 come from. Seeding with
`Sa` and closing once under that generator takes 397 points to 3 001, and at
**four** colours it finds **three** capped rings where the walk universe found
none:

| ring | points | |
|---|---:|---|
| `D = 7/3` | 19 | capped |
| `D = 4` | 10 | capped — de Grey's own |
| `D = 16/9` | 4 | capped |

It detects the known case and two besides. Pointed at **five** colours on the
same 3 001 points: **0 of 7**.

That negative means what the earlier one did not. The universe demonstrably
*contains* capped configurations at four, so its silence at five is a statement
about five rather than about the universe — and by monotonicity it covers every
subgraph that keeps one of those rings.

Four times larger, the same shape of answer. Closing `Sa` once at radius 4.5
gives **8 953 points and 47 724 edges**:

| | rings of ≥ k points | capped |
|---|---:|---|
| `k = 4` | 11 | **4** — `D = 5/9` (36 pts), `D = 7/3` (36), `D = 4` (18, de Grey's), `D = 16/9` (6) |
| `k = 5` | 11 | **0**, in 915 s |

The tell is in the timings: deciding five-colourability took **164 seconds**
against **one** at four colours, so the graph is far tighter at five — and caps
nothing.

> The `int64` guard earned its keep here too. Asking for *two* rounds of
> intersections reached 14 001 points with headroom **1.30**, and the run
> aborted rather than handing back a graph with no edges and calling it
> colourable — which is exactly the silent failure that cost three levels of
> meaningless measurements earlier in this work.


## Two mistakes in the instrument, and what they were hiding

Both were mine, both were structural, and both were found by making the
instrument reproduce de Grey's own construction instead of only searching
past it.

**The carrier was never measured.** Every cap test at five colours had to run
on some graph, and which graph was never examined. de Grey's `H` is
4-chromatic and his lemma caps a centre together with its ring at two colours
out of four: carrier and question carry the same number. That is the
condition, not a coincidence. A cap says the colouring has no room, and
having no room is what chromaticity means — with five colours on a graph that
needs four, one colour is free at every vertex and any ring can be shown all
five by permuting inside the slack.

Sa's universe, 8953 points and 47724 edges, is 4-colourable. So every
five-colour cap test run on an Sa- or Y-seeded universe was asking a
4-chromatic graph to have no room for a fifth colour, and would have returned
zero whatever the geometry inside it. G-seeded universes are the only ones in
this work that have ever been in the right regime; the 26002-point one is
5-chromatic exactly, which is de Grey's own situation one level up.

**The ring scans discarded de Grey's own bite.** Every ring scan here filtered
to distance squared at most 4, on the reflex that a wider ring cannot have two
adjacent points on it. For a palette bound that is harmless. For a bite it
throws away the mechanism, because a bite does not stitch ring points to each
other — it stitches each point to its own image under the turn, and
`2·rho·sin(theta/2) = 1` has a solution at every radius at least 1/2.

de Grey's `Sb` turns `Sa` by cosine 7/8, the bite on the ring of radius 2,
which the filter keeps. His `G` turns `Y` by a relative `2·arcsin(1/8)`,
cosine 31/32 — and that is the bite on the ring of radius **four**, distance
squared 16, thrown away by every scan in this work.

## de Grey's construction is two bites whose radius doubles

Written out, `S -> Sa -> Y -> G` is: close under the order-twelve group once,
then bite twice. The chromatic number does not move on the first bite — `Sa`,
`Y` are both 4-chromatic — it moves on the second.

The two bites are not independent. The first turns `Sa` about the origin on
the ring of radius 2. The second turns `Y` about `(-2, 0)`, which is not an
arbitrary new centre: it is a point **on that first ring**, since the origin's
radius-2 orbit in `Sa` contains it. And the second radius is twice the first.

So the step is: bite a ring of radius `rho` about `c`, move the centre to a
point of that ring, bite a ring of radius `2·rho` about it.

Whether the radius can double again is a question about the field. Since
`sin(theta) = sqrt(4·rho² − 1) / (2·rho²)`, the quantity `4·rho² − 1` must be
a square times one of K's radicands:

| radius | `4·rho² − 1` | in `Q(sqrt3, sqrt5, sqrt7, sqrt11)`? |
|---|---|---|
| 2 | 15 | yes — de Grey's `Sb` |
| 4 | 63 = 9·7 | yes — de Grey's `G` |
| 8 | 255 = 3·5·17 | **no** — needs `sqrt17` |
| 3 | 35 | yes, unused |
| 5 | 99 = 9·11 | yes, unused |

The obvious third level does not exist over his field. Two others do, and
neither has been tried.

## Symmetrising only works at the right centre

Closing `G` under the order-twelve group about the origin gives 18966 points
and 94548 edges. That is twelve times G's 7877 exactly, at 9.97 edges per
vertex, which is G's own density exactly: twelve disjoint copies wearing one
name, 5-colourable for free. `S` straddles the origin so closing it there
fuses; `G` is `Y` turned about `(-2, 0)` and lives in the upper half plane
around `(-2, 2)`, so closing it there does not. Y's centroid, by contrast, is
exactly the origin.

The centre `G` actually has is that pivot. It is a vertex of `G`, 129 of its
1581 points sit at rational distance from it across 31 rings, and the twelve
images about it are centred two apart on a circle of radius two while each has
radius about 2.8 — so they overlap. The closure there, `Gp`, has 13873 points
and 73782 edges, 10.64 per vertex, contains `G` so it needs five colours, and
colours with five so it needs no more.

`Gp` is the first object in this work that is tight and symmetric at the same
time. It has 30 rings of at least six points about its pivot, twelve of them
biteable in K — eleven being turns nobody has applied.

## The cap is abundant at four and absent at five

The contrast is not one of degree.

At four colours, on Sa's universe, at de Grey's exact strength — a centre
together with its ring held to two colours out of four — the scan returns one
every couple of minutes: twenty of them, across five distinct centres, on the
rings `D = 4/9` and `D = 16/9` and `D = 4`. His configuration is not a needle
in a haystack.

At five colours, in every carrier whose chromatic number matches the question:

| carrier | points | test | capped |
|---|---|---|---|
| G's universe | 35132 | 579 balls, 40 centres | 0 |
| `Ga` (origin closure) | 18966 | whole graph, every ring | 0 |
| `Gp` (pivot closure) | 13873 | whole graph, every biteable ring | 0 |

The one exception is free and carries no information: a ring at distance
exactly 1 from its centre is capped because the centre touches all of it, so
the ring loses the centre's colour. Centre-plus-ring is then back to `k`.

Biting `Gp` on each of its wide rings genuinely stitches — `D = 4` adds 30744
cross edges, `D = 16` adds 17712, `D = 9` adds 23496 — and every union is
5-colourable.

## Forcing is absent even at four, which leaves only the cap

A forced pair needs no bite: the spindle converts it straight into another
colour. It had never been censused broadly here because the test was run on
whole graphs, which is expensive. But forcing travels upward exactly as
capping does — "`u` and `v` agree in every `k`-colouring" is "the graph plus
the edge `uv` does not colour", and adding vertices only removes colourings —
so a ball suffices, and the census becomes cheap.

Calibrated on the smallest thing that forces: a rhombus of two unit triangles
forces its two tips to agree at three colours and not at four, and the Moser
spindle built from two of them is not 3-colourable. On Y's universe at four
colours, 740 ball tests around the twenty-five busiest vertices return **zero**
forced pairs.

That is the expected shape rather than a surprise. The local mechanism for
forcing needs the neighbourhood of one endpoint to contain a `K(k−1)`, so that
together with the other endpoint it closes a `K(k)` and leaves exactly one
colour. Unit-distance graphs in the plane have clique number 3, so the
mechanism is available at three colours and nowhere above it. de Grey did not
use a forced pair, and at four colours there is none to use.

## Honest odds

Polymath16 worked on this for years. The chance that this finds a 6-chromatic
unit-distance graph is small, and nothing here did.

What it provides instead is threefold. A correct, fast, fully certifying
search, against which any future claim can be checked in one command. A
**positive structural account**: de Grey's bite reduced to a computed census
and a finite elimination that fits on a page, with the consequence — all three
antipodal pairs forced, not one — that his own presentation understates; plus
the fact that his pruning of two vertices costs two thirds of that conclusion.
And a **precise statement of what is missing**, arrived at by eliminating every
alternative one at a time:

> Rigidity is **global**. Density, rhombus saturation, redundancy and gadget
> density were each measured, each correlates along a peel, and each was then
> tested constructively and moved nothing — spindle density four times `Sa`'s
> eliminates *not one* of its ten patterns. The only operations that have ever
> tightened a census here are the bite and the spindle, and the bite is a
> one-off.

The negatives are recorded to the same standard as anything else: what was
measured, at what cost, and what it does and does not license. Several of them
are corrections to claims made earlier in this same work — the spindle count
that was counting hinges, "saturation is the discriminator" retracted by the
next measurement, a packing estimate whose independent-looking agreement was
algebraically guaranteed, and a silent `int64` overflow that returned a graph
with no edges while the sweep called it colourable. Those are in the record
beside the originals, not in place of them.


### What the second pass added

The account above was written before the instrument was turned on de Grey's
own construction rather than only pointed past it. Doing that produced three
things.

**His mechanism, derived rather than described.** An exhaustive scan of `Sa`
— every vertex as a centre, every radius, palette bounds on the whole graph —
returns his lemma with his numbers: the origin together with the regular
hexagon of radius 2, `(±2, 0)` and `(±1, ±√3)`, held to **two colours out of
four**. The bite that ring admits is `cos 7/8, sin √15/8`, which is `Sb`. The
cap and the bite are the same ring seen twice. A decision procedure — sample
colourings, demand the chosen set miss enough colours in each, verify exactly,
feed the refuting colouring back — reconstructs that set from nothing but the
graph and the question, in 175 seconds. Read as a rule, the whole construction
is two bites whose radius doubles, `2` then `4`, with the second centre a
point of the first bitten ring.

**Two mistakes in the instrument, and one claim withdrawn.** Every five-colour
cap test had been run on carriers that only need four colours, where a spare
colour at every vertex makes any ring showable — those zeros were not evidence.
Every ring scan had filtered to `D ≤ 4`, which discards de Grey's own second
bite at `D = 16`. And a hill-climbing search over free-form sets was withdrawn
after it failed its own calibration: a tight set is an isolated minimum, so a
local search cannot reach one.

**The gap, narrowed to one sentence.** At four colours de Grey's exact
configuration is *abundant* — 37 found in one sweep of `Sa`'s universe, across
five centres. At five colours nothing is there, in any carrier whose chromatic
number matches the question, and not only the cap: the **weak disjunction**,
which is all the bite actually consumes — *some antipodal pair of the ring is
monochromatic in every colouring* — is absent too, across 150 biteable rings
in `G`, 195 in the best carrier built here, and 12 in the pivot closure. So
the shortfall at five is not that a cap is too much to ask for. The weakest
statement the machine can run on is not there either.

And the recursion stops for a reason that is not about colourings at all. The
third level wants radius 8, whose turn needs `√17` — adjoining it costs
nothing and makes the angle exact — but no point of `G` lies 8 from the
radius-4 ring, because `G` only reaches 4.8 from its pivot. Every operation in
the catalogue fills a carrier in; none reaches out. The missing operation is
not another turn.

The tests recompute the numbers rather than quoting them, so a reader who
doubts any figure above can run it.


### What the third pass added: a scale instead of a verdict

Everything above asks one question — is this graph 5-colourable — and gets
one answer, about a hundred times. Two failures were indistinguishable: no
number said which had come closer. The third pass replaced the question.

The **circular chromatic number** χ_c is the least p/q for which a graph maps
to the circular clique K(p/q), whose vertices are p points of a circle with
adjacency at circular distance ≥ q. It satisfies χ_f ≤ χ_c ≤ χ and
⌈χ_c⌉ = χ, so it is a real number living inside the integer, and for every
5-chromatic graph here it lies in (4, 5]. The target is unchanged in
substance and sharper in form: **χ_c > 5 is exactly χ ≥ 6**.

The encoder is checked against known values before any of its answers are
believed: C₅ = 5/2, C₇ = 7/3, C₉ = 9/4, K₃ = 3, K₄ = 4, K₅ = 5, all exact.

**What the scale reads on the graphs here.**

| graph | χ | χ_c |
|---|---|---|
| Moser spindle | 4 | 7/2 = 3.5 |
| `Sa` (397 pts) | 4 | **4 exactly** |
| `Y` (791 pts) | 4 | **4 exactly** |
| `G` (1581 pts) | 5 | ≤ 9/2 = 4.5 |

`Sa` and `Y` refuse all 28 ratios below 4, down to 3 — they sit at the
ceiling of their interval with no circular slack. The Moser spindle does
not, so tightness is a property of the particular graph, not of
unit-distance graphs in general. And `G`, which contains `Y` and is
5-chromatic, maps to K(9/2): it is **not** tight at five. Its 4-chromatic
components reach four exactly; the construction on top of them lands about
half a colour short.

Read as a statement about de Grey's step, it buys roughly half a colour of
χ_c. That is enough to move ⌈·⌉ from 4 to 5, which is why one application
settled χ ≥ 5 — and it is also why one more would not settle χ ≥ 6, since
4.5 plus a half-step is 5.0, whose ceiling is still 5. Two steps reach 5.5,
and ⌈5.5⌉ = 6. The reading is a reading, not a theorem; what is measured is
the table.

**Why every growth run in this project decayed.** They scored each candidate
point by how many sampled 5-colourings it kills, on graphs with more than
half a colour of slack at five. Almost no single point can kill a
5-colouring of a graph that loose, so the score was nearly always zero — a
blind walk in the costume of a hill climb. Scoring at the ratio where the
graph is actually tight, on the same graph and the same pool: the best
candidate kills **120 of 120** homomorphisms where the old score managed
**7 of 250**.

That is a better question, not a working search. Twelve rounds later the
sampler still returned a full 120 fresh homomorphisms each time, because the
number of homomorphisms of a 1600-point graph to K(9/2) is astronomical and
killing the sampled ones leaves the space untouched. **The kill rate is no
more evidence than the solve time was.** Only an UNSAT proves anything.

**Where the difficulty actually sits.** At p/q a neighbour forbids 2q−1 of
the p positions, so blocking a point takes ⌈p/(2q−1)⌉ neighbours. Across
every ratio in (4, 5] with q ≥ 2 — 14/3, 19/4, 24/5, 29/6, 34/7, 39/8, 44/9
— that number is **3**. Only at 5/1 itself, where 2q−1 = 1, does it jump to
**5**. The whole local difficulty is concentrated in the last rung, which is
a precise way of saying why approaching five from below is cheap and
crossing it is not.

**The cone, and exactly which ratios it refuses.** Put a graph H on the unit
circle about a point v. Then v forbids a window of 2q−1 positions and H is
confined to the complementary arc of p−2q+1. Inside an arc, circular
distance equals linear distance, and the graph on M positions with i ~ j iff
|i−j| ≥ q is the complement of a unit interval graph — hence perfect, so its
chromatic number equals its clique number ⌊p/q⌋−1, and it contains a clique
that size. So H maps into the arc exactly when χ(H) ≤ ⌊p/q⌋−1, and v ∪ H
refuses every ratio in (4, 5) precisely when χ(H) = 4.

What the plane forbids is supplying that H: two points of a unit circle at
distance 1 subtend 60°, so a unit circle always carries a subgraph of
disjoint hexagons — bipartite, χ ≤ 2. The criterion needs 4 and the circle
gives 2. The obstruction is old; naming the exact ratios turns it into a
design criterion, and it says where to look next: one centre can never
confine a graph to an arc too short for its chromatic number, but three can,
since three windows cover the circle at every ratio in (4, 5].

**The milestone this opens.** Since χ_c is monotone under subgraphs,
χ_c(ℝ²) ≥ χ_c(H) for any unit-distance H, so every ratio a concrete graph
refuses is a quantitative statement about the plane proved by one UNSAT.
χ ≥ 5 gives only χ_c(ℝ²) > 4, and the fractional number — the quantity
Polymath16 pushed, to 3.8992 — sits below χ_c, so the interval between them
is a gap the usual instruments do not read. **Is there a unit-distance graph
with χ_c > 9/2?** It is strictly stronger than χ ≥ 5, strictly weaker than
χ ≥ 6, and it is a finite question.

#### The instruments the rung is out of reach of

Four routes can be closed off with numbers rather than opinion.

**Counting.** A map to K(p/q) needs p independent sets covering every vertex
exactly q times, so it needs an independence ratio of at least q/p. Turn it
round: a graph refuses K(p/q) by counting alone when its ratio is below q/p.
Screening every graph in this project by a greedy lower bound takes 25
seconds and puts all of them between 0.25 and 0.30, against the 2/9 = 0.2222
that K(9/2) would need. More decisively, for ratio ρ counting proves a
refusal only below 1/ρ, and the best unit-distance graphs known reach
ρ ≈ 0.2565, capping counting at 3.898 — below 4, which χ ≥ 5 already gives.
**For every unit-distance graph anyone has built, counting is strictly
weaker than the chromatic number.** That is χ_f(ℝ²) ≥ 3.8992 sitting below 4,
seen from a new angle.

**Fractional and measurable arguments.** Same counting, so the same cap: a
measurable homomorphism needs m₁ ≥ q/p, and m₁ ≤ 0.2544 caps the route near
3.93.

**Rigidity.** A uniquely k-colourable graph has χ_c = k, which would have
explained `Sa`'s and `Y`'s tightness — and would have made the next rung
demand a uniquely 5-colourable unit-distance graph. Measured instead:
around one 4-colouring of `Sa`, **zero of 100** same-class pairs are forced
to agree and 4 of 100 cross-class pairs forced to differ. Rigidity ≈ 2%
(`Y`: 0.8%), and both are tight anyway. The classical route is not the
mechanism, which also means the next rung does not need that object.

**Greedy growth**, at the slack ratio and at the tight one alike, as above.

#### The Minty side, which is what is left

Goddyn, Tarsi and Zhang: **χ_c(G) = min over orientations of max over cycles
of |C| / min(|C⁺|, |C⁻|)**. Brute force over every orientation and every
cycle reproduces the solver's independent answers five for five — C₃ = 3,
C₅ = 5/2, C₇ = 7/3, K₄ = 4, and the Moser spindle at 7/2, the one value no
textbook supplies. Two computations sharing no code.

A (p,q)-colouring then hands over a good orientation free: order by position
and orient upward. Seeded that way, `Sa` scores 4.0001 and `G` scores
**4.5003** on 1581 points — exactly the promised bound. Two hundred local
moves, each flipping an edge of a cycle witnessing the current score,
**could not get below 4.5**. Evidence, not proof, and of the weak kind; but
it agrees with the UNSAT run, and together they say **`G` is tight at 4.5**.
So the growth aimed at crossing K(9/2) was aimed at the right rung all
along; what failed was the method of crossing.

The witnesses are small. In `G`'s best orientation the cycles realising 4.5
are **80 of length 9**, each with exactly two edges on the minority side,
plus two of length 18 that are doublings — diameters 1.79 to 2.72. Compact,
local, enumerable.

Working out which cycles bind: triangles and 4-cycles are free, lengths 5–9
need ≥ 2 on the minority side, 10–13 need ≥ 3. A cycle with **one** edge the
minority way is a directed path closed by an edge back, so

> **χ_c(G) ≥ 5 iff every acyclic orientation contains a directed path on
> five vertices whose two ends are adjacent.**

And Gallai–Roy says every orientation of a 5-chromatic graph already has a
directed path on five vertices. The entire gap is whether some such path has
its ends a unit apart.

#### Why the ends never are

Measured on `G`: 42 distinct end pairs of directed 4-edge paths, distances
0.29 to 2.39, and **none in [0.99, 1.01]**; seven within 10% of a unit, the
nearest 2.8% off. The hole is forced, by one line of arithmetic. The
orientation comes from the position, adjacency makes each step at least
q = 2, and with p = 9 the highest a 4-edge path reaches is 0 → 2 → 4 → 6 → 8
— four steps of ≥ 2 already total 8, so every directed 4-edge path has
positions **exactly** 0, 2, 4, 6, 8. Its ends sit at 0 and 8, circular
distance 1, below the threshold. They cannot be adjacent, ever. The same
arithmetic explains why 600 starting vertices in a graph with 7877 arcs give
42 end pairs and not thousands.

So a homomorphism's orientation is built, by the wrap-around, to avoid
precisely the configuration that would raise the ratio to 5. `G` comes
within 2.8% of a closure it cannot make while a map survives. Killing every
map is still the only way through — this says exactly what a map is doing to
stay alive.

#### What the map looks like inside

`G`'s nine position classes size 69 to 269; their consecutive unions are all
independent and total 2n exactly, densities averaging 2/9 to the last digit.
All nine share a centroid near (−2.0, 2.0) and a spread near 0.7: **not
stripes, not translates, not a lattice — interleaved throughout.** The map
carries no geometric shape, which is a plain reason why adding rotated
copies of things never aimed at anything.

#### Searching the space of lemmas

De Grey did not grow a graph from a seed. He found a seven-point gadget with
a provable cap — the centre and its radius-2 ring take at most **two of four**
colours — and the construction is that lemma plus a way to make copies
conflict. He found it by insight in 2018. Nobody has enumerated small
configurations and asked each one for its cap, which is a search over
**lemmas** rather than over graphs, and it turns out to cost one solver call
each: *does any proper k-colouring spread all k colours across S?* UNSAT is a
cap.

Two things had to be fixed before it meant anything. A set with a common
neighbour outside it is capped **for free** — if w is adjacent to all of S
then w needs a colour none of them has — so the first version reported every
neighbourhood in `G` as a discovery. And "capped below k" is nearly
worthless when de Grey's cap is 2 of 4; the palette is now measured by
bisection so each lemma's *strength* is reported.

**The control decides whether the silence elsewhere counts.** On `Sa` at four
colours, over 1200 of 39566 candidates:

```
CAP 2 of 4  |S|=6  ring r²=4.000 about vertex 0      ← de Grey's hexagon
CAP 2 of 4  |S|=7  that ring with its centre         ← his gadget, exactly
CAP 3 of 4  |S|=6  ring r²=1.708 about vertex 1      ← one he doesn't mention
```

Found unaided, with his configuration and his exact value.

**The question.** `G` at five colours: 35500 configurations, **0 caps**.
`wide0` at five colours: 40000 configurations, **0 caps**. The carriers were
chosen to make it easy to pass — the cap is monotone *downward* in the
carrier, so `wide0`'s 11047 points give every configuration a better chance
than `G`'s 1581 — and still nothing. 75500 configurations, two carriers,
zero caps at five.

#### A 24-point graph with χ_c = χ = 4

`Sa` refuses every circular clique below 4. Activation literals turn that
into a shrinking problem — one literal per vertex implying it takes a
position, solve under assumptions, and the UNSAT core is a smaller vertex set
— which converged in two rounds from 397 points to 91. Greedy deletion took
it to vertex-minimality:

> **24 points, 54 edges, degrees 3–8, 17 triangles, diameter 3.221.**
> Not 3-colourable, 4-colourable, and refusing **all 92** circular cliques
> below 4 with denominator ≤ 12. So χ_c = χ = 4 exactly.

Exact field coordinates in `data/tight_four.json`; `tests/test_tight_four.py`
recomputes the edges, the chromatic number and the refusals from that file
alone — 11 tests, 3.4 seconds. The Moser spindle is 4-chromatic on **seven**
points but has χ_c = 7/2, half a colour loose. **Seventeen extra points is
what tightness costs at four colours in this family.**

Its shape says where tightness lives: 17 triangles in 24 points, mean degree
4.5, diameter 3.2 — a compact heavily linked cluster, not a long chain of
gadgets. That is the opposite of how the chromatic number is built up.

#### Iterating the step on it moves nothing

| construction | result |
|---|---|
| all 11 rotations by 30° (exact in the field) | 157 pts, 456 edges — **χ_c = 4** |
| one spindle, angle set by cos θ = 1 − 1/(2d²) | 88 of 552 pairs admit one — **χ_c = 4** |
| accumulated spindles, 24→38→75→145→269→519→1037 | 3683 edges — **χ_c = 4 throughout** |

`G` reaches 4.5 with 1581 points; this reaches 1037 and stays at 4. At
comparable size de Grey's construction gets half a colour further, so **his
choice of gadget and angles does work that repetition does not reproduce.**
It is the old invariant with a finer reading: gadget density is 1/(new points
per copy) and does not depend on the count, so doubling the graph doubles
copies and points together — and on the circular scale that shows as χ_c
staying at *exactly* 4 with no drift across a fortyfold size increase.

#### A synthesis, and its falsification

Caps are abundant at four and absent at five; `Sa` and `Y` are tight at four
and `G` is loose at five. Read as one fact, that says **caps live where the
carrier is tight** — a cap asserts the colouring has no room, tightness
asserts the same globally.

The tight cores falsify it. Both the 91-point and the 24-point cores refuse
every ratio below 4, so they are tight in exactly that sense:

| | tight at 4 | caps at 4 |
|---|---|---|
| `Sa`, 397 pts | yes | **yes** (2 of 4) |
| core, 91 pts | yes | **no** (0 of 2214) |
| minimal core, 24 pts | yes | **no** (0 of 124) |

**The two properties live in different parts of the graph.** The 24 points
carry all of `Sa`'s tightness and produce no cap; `Sa`'s caps come from the
other 306. A small compact core carries the tightness, the bulk around it
carries the cap — which is consistent with the monotonicity already recorded,
but the synthesis read a correlation off two points instead of drawing the
consequence.

What survives is weaker and honest: `G` has no caps at five *and* is not
tight at five, so tightness may still be **necessary** — nothing here tests
that. What is measured is that it is nowhere near sufficient. So "find a
carrier tight at five" is not the programme either; it would need bulk as
well, and bulk is exactly what the density measurements say cannot be added
without diluting.

### What the fourth pass added: a grammar, and a graph that is not his

The third pass ended by saying that "try another seed" is not a five-minute
experiment but a project: reproducing a construction of de Grey's scale in a
different field. Starting that project meant reading his design instead of
guessing at it, and the design turned out to have a grammar nobody seems to
have written down.

#### Every construction is a word in spindle letters

A rotation by `2·arcsin(1/(2r))` about a centre `c` sends **every** point at
distance exactly `r` from `c` to a point at distance exactly `1` from itself —
the chord is `2r·sin(t/2) = 1` by construction. Its cosine is `1 − 1/(2r²)` and
its sine is `√(4r²−1)/(2r²)`, so the rotation is rational in `r²` together with
one radical, `√(4r²−1)`.

Call `(c, r²)` a **spindle letter**. A construction is a word in those letters,
and the field it needs is the compositum of their radicals. `G` is a three-letter
word:

| letter | where | `4r²−1` | radical |
|---|---|---|---|
| `r² = 3` | inside `S` itself | 11 | `√11` |
| `r² = 4` | about the origin | 15 | `√3·√5` |
| `r² = 16` | about `(−2,0)` | 63 = 9·7 | `√7` |

and `ℚ(√3,√5,√7,√11)` is exactly what those three radii force. It is not a
choice; it is a consequence. His remark that the construction could not have
been found inside `ℚ(√3,√11)` is the same statement read backwards: the letters
at `r² = 4` and `16` are the two that leave it.

The alphabet is much larger than the three letters he used. On `Sa` the circles
whose spindle costs **no new radical at all** include `r² = 5/9` (twelve points,
`√11`), `7/3` (nine, `√3`), `7` and `13/3` (four each, `√3`), beside `r² = 1`
and `1/3`, which are the 60° and 120° rotations and therefore already symmetries
— a letter that is already a symmetry of the carrier buys nothing. His own
`r² = 4` has the **smallest** hinge in the whole list, six points, and is one of
the two he paid a new radical for. So the hinge count is not what he was
maximising.

#### A pure hinge cannot raise the chromatic number

It cannot be, and the reason is three lines. Let `H'` be a disjoint copy of `H`
and let the only new edges be `v–v'` for `v` in some set `R`. Take any proper
`k`-colouring `c` of `H` with `k = χ(H) ≥ 2`, and let `σ` be a fixed-point-free
permutation of the `k` colours — a `k`-cycle will do. Then `c' = σ∘c` is proper
on `H'`, and `c'(v) = σ(c(v)) ≠ c(v)` for **every** `v`, not merely for `v ∈ R`.
So the glued graph is still `k`-colourable however large `R` is.

Measured on de Grey's own two glues, the interfaces are:

| | shared points | cross edges | of which hinge |
|---|---|---|---|
| `Sa ∪ ρ(Sa) = Y`, 397 + 397 | 1 | 6 | 6 |
| `Ya ∪ Yb = G`, 791 + 791 | 1 | **1** | 0 |

`G` is 1582 points joined by **a single edge and a single common vertex**. The
six-edge hinge below it cannot have raised anything — and indeed `Y` is still
4-colourable. The fifth colour comes from the one incidental edge.

#### So `G` is a Moser spindle with `Y` as the rhombus

`Ya` and `Yb` are two rotations of `Y` about `(−2,0)`, so they share that pivot;
the one cross edge joins the two images of a single point `q` of `Y` at distance
4 from it. For that to be a contradiction, `Y` has to satisfy

> in **every** 4-colouring of `Y`, the pivot and `q` take the same colour,

and the solver says it does, on both sides. Then the two copies agree at the
pivot, hence agree at the two images of `q`, and those are one apart. That is
the whole of it. The rhombus forces its tips equal at three colours; `Y` forces
`(pivot, q)` equal at four.

#### The glue manufactures the forcing, and `G` has none at five

`Sa` has **no** forced-equal pair at four colours. Not a sample — a proof: forty
explicit 4-colourings separate all 78 606 of its pairs, and a pair that differs
in some colouring is not forced. `Y` has six. The glue made them out of a
carrier that had none.

The same instrument, run on `G` at five colours, separates all **1 248 990**
pairs with forty explicit 5-colourings. So `G` has no forced-equal pair at five,
and **cannot be spindled to six by de Grey's own step**. That is a complete
negative result about the most natural next move, and it cost ten seconds
because the filter is `O(colourings × solve) + O(n)` rather than `O(n²)`.

#### The cap is not what does the work

de Grey glues along a *capped* circle: the six points at distance 2 from the
origin show at most 2 of 4 colours. Enumerating the colour patterns that circle
can carry gives exactly ten classes — one monochromatic, nine with two colours —
which is his lemma, recovered without being told it. And it is not a small
gadget: shrinking `Sa` while keeping the lemma still needs **358 of the 397**
vertices. It is a global property, and nothing to transplant.

But gluing along circles that are **not** capped manufactures forcing just as
well, and usually more of it. That is what reopens the route.

#### A 5-chromatic graph that does not live in his field

Glue `Sa` to its image under the 60° rotation about a **vertex** — the glue
circle is that vertex's own unit circle, twenty points, uncapped, and the
rotation costs nothing. The 570-point union has **eight** forced-equal pairs at
four colours, all at squared distance `64/9`. Spindle one of them:

```
Z  =  1139 vertices,  6475 edges,  χ(Z) = 5
```

The spindle at `64/9` has `cos = 119/128` and `sin = 384√247 / 16384`, so `Z`
lives in `ℚ(√3, √11, √247)` with `247 = 13·19`. And it is not a redrawing of
anything of his: squared distances are invariant under every isometry of the
plane, so the field they generate is an invariant of the graph rather than of
this picture of it — and `Z` has a squared distance with a `√741 = √3·√247`
component, which `ℚ(√3,√5,√7,√11)` cannot express. **No congruent copy of `Z`
lies in the field `G` needs.**

The 39-point seed is de Grey's. The assembly — glue at an uncapped unit circle
about a vertex, then spindle the pair that appears — is not, and the result is
28% smaller than `G`. It is recorded exactly in `data/five_247.json` and
re-derived from those coordinates alone, edges included, by
`tests/test_five_247.py`.

That does not move `χ(ℝ²) ≥ 6`. What it does is show the ladder is a mechanism
and not a coincidence: **cap or no cap, a glue manufactures forced pairs, and a
forced pair at a spindleable distance is one rotation away from another colour.**
The rung at six now has a single explicit requirement — a 5-chromatic carrier
with a forced-equal pair at five colours — and an instrument that can certify
its absence in seconds rather than assert it from a sample.

#### The four-colour side improves without limit; the five-colour side does not move

The glue is a densifier that keeps the carrier rigid, so it can be iterated.
Each level takes the highest-overlap glue available and re-measures:

| level | n | mean degree | free@4 | forced pairs at 4 | its spindle | free@5 | forced at 5 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (`Sa`) | 397 | 9.94 | 0.00% | **0** | — | — | — |
| 1 | 570 | 11.36 | 0.00% | **8** | 1139 | 10.18% | **0** |
| 2 | 679 | 12.05 | 0.00% | **27** | 1357 | 10.10% | **0** |
| 3 | 782 | 12.54 | 0.00% | **52** | 1563 | 10.88% | **0** |
| 4 | 880 | 12.86 | 0.00% | … | | | |

The size growth decays — ×1.44, ×1.19, ×1.15, ×1.13 — because the available
overlap climbs with each level (224/397, 461/570, 576/679). Mean degree rises
monotonically, rigidity at four holds exactly, and the forcing grows roughly as
the square of the level. **None of it reaches five.** The spindled graphs hold
at 10–11 % slack with no trend and no forced pair, at every level.

Spending all the forcing at once does not help either. `H` has eight forced
pairs; spindling all eight simultaneously — the copies sharing the whole of
`H`, not translated copies of a finished graph — gives 5122 vertices at mean
degree 11.71, still 5-colourable, slack still 12–14 %. The gadget-density
arithmetic predicts exactly that: each extra spindle costs 569 new points per
5-chromatic copy where the measured threshold is 6.5.

#### Rigidity is not the gate, and there is no gradient after all

Two data points made rigidity look like the requirement: `Sa` is at 0.00 % slack
at four and its glue forces eight pairs; `G` is at 17 % at five and its glue
forces none. So thin `Sa` and watch. Deleting the same glue's worth of vertices
and re-measuring:

| deleted | n | free@4 | forced pairs |
|---:|---:|---:|---:|
| 0 | 397 | 0.00% | 8 |
| 4 | 393 | 0.00% | 8 |
| 5 | 392 | 0.00% | 7 |
| 7 | 390 | 0.26% | 6 |
| 10 | 387 | **0.00%** | **0** |

**The forcing dies while the slack is still exactly zero.** Ten deletions out of
397 — two and a half per cent — and the carrier is every bit as rigid by the
measure that was supposed to explain it. Deleting the ten *lowest-degree*
vertices instead leaves all eight intact and even raises the mean degree. So
the slack is not what the glue is consuming, the 10 % at five colours is not the
obstruction, and the gradient this pass was steering by does not exist. The
earlier section's verdict stands after all, for a different reason than it gave.

*(The first version of this experiment re-chose the best-overlap glue for each
thinned carrier and picked near-symmetries — overlap 393 of 395, union 397 — so
its zeros measured that choice and nothing else. The numbers above hold the
glue fixed.)*

#### Three copies, which need only a palette of two

Everyone glues two copies, because the spindle is a two-copy device. If
`|s − q|² = 1/3` then `q` and its images under the 120° and 240° rotations about
`s` form an equilateral triangle of side exactly 1, so

    U = H ∪ rot120_s(H) ∪ rot240_s(H)

is `k`-colourable only if three `k`-colourings of `H`, agreeing on every shared
point, give `q` three different colours. That demands a palette of **two** where
the spindle demands a palette of one — strictly weaker — and `rot120` costs `√3`,
which every carrier here already has. Four copies are not available: four points
pairwise one apart do not exist in the plane, so three is the whole of the extra
room.

Scanned by overlap on `Sa` at four and on `G` and `Z` at five, every union is
colourable, up to overlap 1031 of 3417 on `Z`. The route is open; the carriers
are not good enough for it.

#### What the wall actually is

Putting the measurements together, the obstruction is not slack, not density,
not saturation and not redundancy:

> `Sa` is rigid at four because it packs **Moser spindles at 1.74 new points per
> copy**. The ladder needs that kind of packing at the colour it is attacking.
> At five the critical gadget is a 5-chromatic unit-distance graph, and the
> smallest known has **509 vertices**, where the measured onset needs at most
> **6.5 new points per copy**.

So `χ(ℝ²) ≥ 6` runs through a *small* 5-chromatic unit-distance graph — which is
an open problem in its own right, and the one place where a new construction in
a new field is worth something. That is what `Z` is for.

#### Why four works and five does not, as a number

The glue forces because agreeing on the shared set pins the rest of the
colouring. So what decides it is neither slack nor density but **how many
distinct patterns a small set of vertices can carry** over all proper
`k`-colourings. A carrier whose interface admits a handful of patterns leaves
the second copy no freedom; one that admits hundreds leaves the σ-argument
intact.

Eight high-degree vertices, 1500 colourings each, counted up to permutation of
the colours:

| carrier | `k` | distinct patterns | saturated? |
|---|---:|---:|---|
| `Sa` | 4 | **72** | yes — 63, 70, 72, 72 |
| `H` = `Sa` glued | 4 | **38** | yes, flat from 200 on |
| `G` | 5 | **653** | no — 44 % of colourings still new |
| the 807-vertex graph | 5 | **921** | no — 61 % still new |

At four colours the interface space closes. At five it does not close at all,
and is an order of magnitude larger.

**A correction, made the same day.** Reading those two rows together — 72 for
`Sa`, 38 for `Sa` glued — as *"the glue halves the interface"* was wrong: each
probe was the eight highest-degree vertices **of its own graph**, so they are
different vertex sets. Pinning the same eight points by coordinate and gluing
repeatedly gives

| | depth 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| `Sa`, `k=4` | 72 | **59** | 59 | 59 |
| the 807, `k=5` | 689 | **693** | | |

so at four the glue contracts the interface **once** and then plateaus, and at
five it does not contract at all. There is no rate to extrapolate and no depth
at which this would close. What survives — and it is the part that matters — is
the absolute gap: **59 against 689**, with no saturation at five however many
colourings are drawn. And since the forcing does keep growing with depth (8
pairs, then 27, then 52), a fixed eight-vertex window sees the contrast between
four and five without seeing the mechanism that produces it.

*(Two corrections this needed, both of which produced confident nonsense first.
The encoding deliberately omits at-most-one clauses — sound for deciding
colourability, since the edge clauses already make adjacent colour **sets**
disjoint — but wrong for **reading** a colour off a model, where a vertex with
three true colour variables reads as whichever is smallest. Without
at-most-one, an eight-vertex interface reported **one** pattern over four
hundred colourings. And blocking alone does not diversify: forbidding the last
solution on forty random vertices lets the solver change one of them and leave
everything else, so a fixed interface still reports one pattern — out of
laziness, not constraint. Randomised polarity moves the whole assignment;
blocking guarantees it moves at all.)*

#### Two solver facts, so they are not paid for twice

Randomised decision polarity is what makes the forced-pair filter work. On a
tight graph, random **assumptions** are refused almost always — forty tries on
`Y` at four colours produced nothing at all — while random **phases** steer
minisat into a genuinely different corner every time, and that is how 78 606
pairs of `Sa` and 1 248 990 of `G` were separated.

But **cadical ignores `set_phases`.** Twenty "different" colourings of a
6607-vertex orbit came back identical and left 4 366 463 surviving pairs, which
is no filter at all. And **full phase randomisation actively hurts minisat on a
large loose instance**: fifteen minutes on a 6607-vertex 5-colouring that
cadical settled in **four seconds**, because the random hints fight the solver's
own heuristic. Blocking a random sample of the last solution works whatever the
solver does with hints, and took the same orbit from 4 366 463 surviving pairs
to zero.

#### Symmetry buys overlap and spends slack, and the slack is worth more

Overlap is the resource, and the deficit is plain: `Sa`'s best glue reuses 56 %
of it because `Sa` is a `D6` orbit, while the spindled 5-chromatic graphs top
out at 39 % because the spindle rotation is about a vertex and breaks the
symmetry. Restoring it costs 6607 points rather than twelve times 951, since
`Sa` inside is already fixed by the group — and it **loosens**:

| | mean degree | free@5 | forced pairs at 5 |
|---|---:|---:|---:|
| the 951-vertex graph | 10.87 | 11.46 % | 0 |
| its `D6` orbit, 6607 points | 11.19 | **13.14 %** | **0**, certified |

Twenty-four explicit 5-colourings separate all 21.8 million pairs of the orbit.

### What the fifth pass added: a group of our own

The fourth pass ended with the interface measurement and a wall. The fifth
begins with a question that turned out to be exactly right: *if the `D6` orbit
does not help, is that because `D6` is not our group?*

It is not. Measured, by searching for every isometry that maps a point set onto
itself — any such map fixes the centroid, so each candidate is determined by
where it sends one vertex, and the whole group is computable in `O(n²)`:

| | isometry group |
|---|---:|
| `Sa` | **order 12** (`D6`) |
| every graph built from it here | **order 1** |

The glue rotation is about **one** vertex and the spindle about **one** pivot,
and each destroys every symmetry `Sa` had. Taking the `D6` orbit of the
finished graph afterwards imposes `Sa`'s group on an object not shaped for it,
which is why it loosened rather than tightened.

#### Never break it instead of repairing it

Both operations respect conjugation — `g·rot_w·g⁻¹ = rot_{g(w)}` for `g` in the
group, and `g(Sa) = Sa` — so gluing at **every vertex of an orbit at once**
leaves the union invariant, and the forcing, being equivariant, arrives in
whole orbits. The same argument lets the spindle be applied at every pivot of a
forced orbit simultaneously.

| carrier | n | mean degree | free@4 | forced pairs |
|---|---:|---:|---:|---:|
| `Sa` | 397 | 9.94 | 0.00 % | **0** |
| sequential chain, 3 glues | 782 | 12.54 | 0.00 % | 52 |
| **symmetric glue, 6 centres at once** | **1021** | **13.34** | 0.00 % | **153** |

Three times the forcing at a comparable size — and a forced distance the
sequential chain never produced: nine pairs at `d² = 64/3`, whose spindle needs
`√759 = √3·√11·√23`, a third field.

#### The first 5-chromatic graph here that carries a symmetry

Spindling that forced orbit over all six of its pivots keeps the invariance:

```
n = 7141   m = 47682   mean degree 13.35   χ = 5   C6-invariant
```

The group is `C6` and not `D6`: the reflection is not in it, because the glue
centres form a rotation orbit only. Spending **both** forced orbits at once —
twelve spindles, still invariant, in `ℚ(√3,√11,√23,√247)` — gives
`n = 13261`, `m = 88548`, and `χ = 5` again.

What does change is the cost. Cadical, with a triangle pinned throughout:

| | | |
|---|---:|---|
| 6607 points, symmetrised *after* the fact, no spindle | **4 s** | |
| 7141 points, one symmetric spindle | **322 s** | 80× |
| 13261 points, two symmetric spindles | **1718 s** | 430× |

Four hundred times the work across the series for the same verdict. It is the
only monotone signal this project has produced — and it is worth exactly what
the earlier measurement says it is worth: `uniSa` maps in 13 seconds and
`deepgrow`, half the size and denser, in 2853, for the same answer. **Cost is
not evidence.** It is recorded as a direction, not a result.

#### Which orbit of centres, and a correction

The first symmetric carrier used the orbit of `Sa[25]` because that vertex had
come up earlier. Ranking all 38 distinct orbits by the density they produce
shows it is near the bottom:

| orbit | centres | n | mean degree |
|---|---:|---:|---:|
| `Sa[265]` | 12 | 2689 | **15.92** |
| `Sa[253]` | 12 | 2605 | 15.75 |
| … | | | |
| `Sa[25]` | 6 | 1021 | 13.34 |
| the origin | 1 | — | nothing: `rot60` about it is a symmetry of `Sa` |

and stacking the best orbits keeps climbing — 15.92, 16.81, 17.48, 17.75,
18.14, **18.32** at six orbits and 6043 points — with the full group of order
12 intact at every step.

**But density is not the lever, and reading it as one was wrong.** Every one of
those carriers, up to mean degree 18.32 — nearly double `Sa`'s 9.94 and half as
dense again as anything the sequential chain reached — is still 4-chromatic,
still exactly 0.00 % free, and cadical 4-colours each in **under a second**.
Raising the degree did not make the colouring problem harder at all. What makes
it harder is the spindle: the 7141-vertex graph, at mean degree 13.35, costs
322 seconds where a 6607-vertex graph of the same degree costs 4. The
constraint that matters is whether a forced pair has been spent, not how many
edges the carrier carries.


## Forced pairs compose, and the composite distance is a free parameter

Every construction so far took the field it was handed. The radii pick the
radicals: `r² = 3` needs `√11`, `r² = 4` needs `√15`, `r² = 16` needs `√7`, and
`ℚ(√3,√5,√7,√11)` is not a choice but a consequence. Composition inverts that.

Let `H` force `c(v) = c(q)` in every `k`-colouring, with `|v − q| = D`, and let
`τ` be the isometry carrying `v` to `q` whose rotational part is `R_φ`:

    τ(p) = q + R_φ (p − v)

`τ(H)` is a congruent copy, so it forces `c(τv) = c(τq)`, that is
`c(q) = c(τq)`. Forcing is transitive, so `H ∪ τ(H)` forces `c(v) = c(τq)` — a
**new** forced pair — and with `u = v − q`,

    v − τ(q) = u + R_φ u,        |u + R_φ u|² = 2 D² (1 + cos φ)

The composite distance sweeps **all of `[0, 2D]`** as `φ` turns, and the angle
landing on a chosen `d` is

> `cos φ = d²/(2D²) − 1`, **rational whenever `d²` and `D²` are.**

Only `sin φ` carries a radical. With `D² = 64/9` and `d² = p/q`:

    cos φ = (9p − 128q)/(128q)          sin φ = 3√(p(256q − 9p))/(128q)

so `√(p(256q − 9p))` is the entire arithmetic cost, and **choosing `p` and `q`
chooses the field**. Four targets, each built from the 1021-point symmetric
carrier, with the composite distance checked as an exact field element, the
composite forcing confirmed by the solver rather than assumed, and the result
tested for four colours:

| `d²` | radical | field | n | spindle |
|---|---|---|---:|---|
| 1 | `√247` | `(3,5,7,11,247)` | **2041** | **not needed** |
| 1/3 | `√759 = 3·11·23` | `(3,5,7,11,23)` | 4061 | yes |
| 2 | `√476 = 4·7·17` | `(3,5,7,11,17)` | 4081 | yes |
| 4 | `√880 = 16·5·11` | de Grey's own, by another route | 4081 | yes |

`d² = 1` is the case worth keeping: the composite pair lands at distance
exactly 1, so it is an **edge**, and the chained union refuses four on its own —
half the vertices and no second rotation. Its radical is the one the ordinary
spindle at `64/9` already needs, so that case is a sanity check rather than a
new field. The others are new.

### And it carries density up to five

This was the standing bottleneck. Stacking orbits of glue centres takes a
4-chromatic carrier to mean degree 18.32, and every one of those carriers is
4-coloured in under a second — density alone never bought a chromatic number.
Meanwhile every 5-chromatic graph here topped out at 13.82, because a spindle
adds a sparse second copy.

The chain tuned to 1 is *two copies of the carrier*, so it keeps the carrier's
degree:

| carrier | n | deg | chained n | chained deg |
|---|---:|---:|---:|---:|
| symmetric glue | 1021 | 13.34 | 2041 | 13.35 |
| two stacked orbits | 3463 | 16.81 | 6925 | 16.81 |
| **ten stacked orbits** | 6235 | 18.47 | **12469** | **18.48** |

A 5-chromatic unit-distance graph at mean degree 18.48, built in 27 seconds,
and with no new radical — `cos φ = −119/128`, `sin φ = 3√247/128` is already
the carrier's own field.

## The null model was wrong twice, and the raw numbers say it better

`free@k` counts the vertices with a spare colour, and a vertex of degree `d` is
free with probability about `(k−1)(1−1/(k−1))^d` under a random neighbourhood.
The honest null is the **average of that over the degree sequence**, not its
value at the mean degree. The function is convex, so by Jensen the mean-degree
version is strictly smaller whenever the degrees are spread — and every graph
here is a union of rotated or translated copies, dense in the middle and thin
at the rim, spread by about 4.6.

Two claims made against the wrong null are withdrawn: *"the Minkowski sum with
the hexagon is 0.8× the law, worse than random"* and *"the tuned chain is
0.62×"*. Against the per-vertex null nothing is worse than random:

| graph | n | deg | null | measured (12 colourings) | ratio |
|---|---:|---:|---:|---:|---:|
| `five_247_c` | 803 | 10.12 | 30.92 % | 15.73 ± 1.00 % | 0.51 |
| `five_247_b` | 951 | 10.87 | 27.18 % | 13.62 ± 1.33 % | 0.50 |
| `five_247` | 1139 | 11.37 | 24.38 % | 12.50 ± 0.86 % | 0.51 |
| `five_tuned_1_1` | 2041 | 13.35 | 16.00 % | 13.86 ± 1.75 % | 0.87 |

The 5-chromatic graphs beat the null by a steady factor of two; the tuned
chain — two copies joined at a point rather than interlocked — by only 1.15.

The per-vertex null also relocates the target: at mean degree 18.48 the
mean-degree law predicts `free@5 = 0.49 %` and the per-vertex null **7.09 %**,
and the factor of fourteen is the **boundary**. `free@5` is dominated by the
low-degree tail — a vertex of degree 6 is free with probability 0.71 — and a
finite unit-distance graph is a patch of the plane, so it always carries a rim.
Stacking orbits adds rim as fast as it adds middle.

### And then the per-vertex null fails too

The densest object measured, 6925 points at mean degree 16.81, comes back at
`free@5 = 16.40 %` against a per-vertex null of 9.67 % — **1.7 times more free
than random**, which no structural mechanism can produce and which therefore
condemns the null rather than the graph.

The reason is the bipartite-neighbourhood theorem, showing up quantitatively.
A neighbourhood is a union of paths and hexagons, and a proper colouring of a
path uses **two** colours. So the colours on `N(v)` are not a random draw from
`k−1` values at all: they are drawn from a structured distribution that
strongly favours few colours, and a missing colour is far more likely than any
independence assumption allows. Against a baseline the geometry forbids, a
ratio means nothing.

What the measurements say without a baseline is simpler and stands on its own:

| graph | n | mean degree | free@5 |
|---|---:|---:|---:|
| `five_247_c` | 803 | 10.12 | 15.73 % |
| `five_247_b` | 951 | 10.87 | 13.62 % |
| `five_247` | 1139 | 11.37 | 12.50 % |
| `five_tuned_1_1` | 2041 | 13.35 | 13.86 % |
| `five_dense_2` | 6925 | 16.81 | 16.40 % |

> **`free@5` is flat at 12–16 % across a 66 % rise in mean degree.** It does not
> trend down; density does nothing to it. Meanwhile `Sa` reaches exactly
> **0.00 %** at 397 points with **minimum degree 4**. Rigidity is not a
> quantity these constructions move at all — which is what the bipartite
> neighbourhood said in advance, since a vertex cannot be pinned locally at
> four colours or more.

The cost is worth recording too: finding a single 5-colouring of that
6925-point graph took cadical **8921 seconds**, against 50 s for the 2041-point
one. The instances are hard. They are also satisfiable.

## Both relations are empty at five

Every filter here had hunted pairs forced to **agree**, since that is what the
spindle consumes. The bipartite neighbourhood points at the other one: a
neighbourhood has maximum degree 2 *and no 4-cycle* — four steps of ±60° cannot
sum to 360° — so a degree-4 vertex has at most 3 edges among the 6 pairs of its
neighbourhood, and pinning it at five colours needs at least **3 of those pairs
forced apart while non-adjacent**.

Forced-apart also closes the problem by itself, with no rotation at all: five
points pairwise forced apart use all five colours in every 5-colouring, and a
sixth forced apart from all five has nothing left. Six pairwise forced apart
cannot sit inside a 5-colourable graph, so five is the ceiling and the sixth
point is what a construction step would have to supply.

The filter is the mirror image and certifies the same way — a pair that agrees
in any exhibited proper colouring is **proved** not forced apart:

| graph | n | non-adjacent pairs | rounds to empty | survivors |
|---|---:|---:|---:|---:|
| `five_247_c` | 803 | 253 642 | 140 | **0** |
| `five_247` | 1139 | 512 342 | 85 | **0** |

Two seconds and seven seconds. At five colours **both relations are empty**:
nothing is forced to agree and nothing is forced to differ.

## All 25,493,370 pairs of the symmetric graph, settled

The 7141-point `C6`-invariant graph has no pair forced to share a colour in
every 5-colouring, and the statement is now complete rather than partial:

| | pairs |
|---|---:|
| eliminated by exhibited 5-colourings, through the group-expanded filter | 25 491 171 |
| candidates surviving | 2 199 |
| orbit representatives, since forcing is equivariant | **376** |
| forced | **0** |

Three things had to be right. A pinned triangle is free for *deciding*
colourability but destroys colour symmetry, so the usual shortcut — "`x = 0` and
`y = 1` is impossible, hence they agree" — is unsound there; the test forbids
the pair from sharing **any** colour instead. The per-pair selectors gating
those clauses must be **assumed false** for every pair not under test, since
left free they are unconstrained variables the solver may set true, switching
on all 376 constraints at once — and cadical ignores `set_phases`, so
assumptions are the only switch. That took the base solve from over twenty
minutes to 428 s. And the 71 410 at-most-one clauses, which matter only when a
colour is read off a model, were dropped, because nothing is read here.

## A floor that cannot be lowered by deletion

`data/five_247_c.json` — 803 points, `ℚ(√3,√11,√247)` — is **vertex-critical**.
All 803 vertices checked one at a time, none removable.

The check is cheap precisely because the answer is yes. Asking *"does `H − v`
still refuse four?"* asks the solver to **refute** `H − v`, which is the slow
direction; if `v` is essential then `H − v` is 4-colourable and a colouring
comes back fast. Only a removable vertex costs a slow proof, and there are
none: 803 calls in 1389 s, against 47 s for a single refutation of the whole
graph — itself affordable only because a pinned triangle deletes the `4!`
symmetric copies of every refutation, taking it from over five minutes to 47 s.

## Two results re-derived that were already here

Twice this pass a theorem was worked out from scratch that the earlier passes
had already recorded — the bipartite neighbourhood (and with it *rigidity is
not local*), and consuming a disjunction with a stack of rotated copies. The
credit belongs to those sections; what the new pass adds is narrower and is
stated as such: the consequence that local pinning needs `χ(N(v)) = k−1` and so
exists only at `k = 3`, the absence of 4-cycles in a neighbourhood, and the
**two-radius** form of the stack, where the options sit at different radii, the
pigeonhole becomes a statement about two circulants at once, and one of them
must contain an odd cycle — which is what pins one radius to `1/√3` in any
multiquadratic field and frees the other entirely.

## What a forced pair costs, and the 60° grading that explains the wall

Two measurements this pass changed what the search should be doing, and one
theorem explains both.

**A forced pair costs the whole near-critical graph.** `five_247_c` is
5-chromatic and *vertex-critical*, so `H = G − p` is 4-colourable and
`μ₄(H,p) = 4` for **every** one of its 803 vertices — 803 ceiling points, free
of charge. `μ₄ = 4` alone does not make `N(p)` a rainbow: five points carrying
four colours leave one pair sharing. Pairwise forcing needs the cap attained,
`|N(p)| = k`, and exactly two vertices have degree 4. At `p = 315`,
`N = {130, 461, 561, 757}` holds one 60° edge, so five pairs there are
genuinely forced apart. Forcing is monotone in the vertex set, so binary
searching the smallest distance-ordered **prefix** that still forces each pair
prices it in about ten solves:

| pair | `d²` | smallest prefix | radius |
|---|---:|---:|---:|
| (130,461) | 2.124094 | **802 of 802** | 6 |
| (130,561) | 1 | 2 of 802 | 0 |
| (130,757) | 0.028382 | **802 of 802** | 7 |
| (461,561) | 1/3 | **802 of 802** | 6 |
| (461,757) | 2.457427 | **802 of 802** | 6 |
| (561,757) | 1.304951 | **802 of 802** | 7 |

Unanimous. Only the 60° edge is local; every pair forced *for a reason* needs
all of it, and dropping the single farthest vertex already breaks the forcing.
So a forced pair exists only one vertex short of `(k+1)`-chromatic, and hunting
one at five as a stepping stone to a 6-chromatic graph is circular. De Grey did
not find a 5-chromatic graph by finding forced pairs at four; he built one, and
the forced pairs came with it. **Construction is the route; forced pairs are the
receipt.**

**The 60° grading.** Inside `N(p)` every edge is a 60° step round the unit
circle, so along any path the angle moves by ±60° per step and the parity of the
path length is the parity of the angle index. A component is therefore a
self-avoiding walk on `ℤ/6` with ±1 steps: at most **six** points, all in one
coset of 60°, and the only possible cycle is the hexagon itself. And a
2-colouring of `N(p)` *is* the parity:

| separation | `d` | under `\|c(N(p))\| ≤ 2` |
|---|---|---|
| 60° (index 1) | 1 | apart — they are adjacent anyway |
| 120° (index 2) | √3 | **monochromatic, automatically** |
| 180° (index 3) | 2 | **apart, automatically** |

Checked rather than assumed: over the candidate neighbourhoods of the 803-,
2041- and 6925-point graphs, index parity and bipartition class agree on every
pair in every component. **Zero violations.**

This kills the one construction whose hypothesis survives its own rotation. If
a 5-colouring of `G' = ⋃ρⁱG` has `|c(N_{G'}(p))| ≤ 2` then — because `ρ` fixes
`p` and carries `N_G(p)` into `N_{G'}(p)` — each copy's restriction is an escape
colouring *of that copy*, so every copy contributes its own escape conclusion
and the conclusions chain. A conclusion at separation `θ` links a point to the
one `θ` further round; the colour classes are cosets of `⟨θ₁,θ₂,…⟩`; and the
contradiction wanted is two monochromatic points 60° apart. But
`⟨120°⟩ = {0,120,240}` misses 60° — the classes are the two inscribed triangles
— and by the grading, 120° is the *only* separation the hypothesis can ever
hand over. `⟨120°,180°⟩ = ⟨60°⟩` would close, and so would `⟨90°,120°⟩ = ⟨30°⟩`;
180° comes out forced *apart*, and 90° means `d² = 2`, which no triangular
lattice ever realises — **2 is not a Loeschian number**, being inert in the
Eisenstein integers with norm 4. Measured: zero 90° pairs in all four graphs
scanned. The stack reproduces the escape hypothesis instead of contradicting it,
for every graph, not just ours.

**The burden, and a heuristic that was backwards.** Blocking `p` means refuting
every proper colouring of `N(p)` that uses at most four colours. That count is
exactly computable, and on the 803-graph it is 2 380 for `|N| = 5`, 10 820 for
6, 28 240 for 7 — about 4.5× per extra neighbour, so a 30-point neighbourhood
(five hexagons, by the grading) carries a burden of order `10¹⁴`. The floor is
`|N| ≥ 5`. **The cheapest blocked point has exactly five neighbours**, and every
`μ` scan here had filtered to `|N| ≥ 8` or `≥ 10`. The ceiling at four says the
same from the other side: it is attained at `|N| = 4`, the minimum.

So the small neighbourhoods were scanned for the first time — all 802 candidate
points of the 803-graph with `5 ≤ |N| ≤ 7`, exactly, no budget. `μ₅ = 2`
throughout (`μ₅ = 1` at 11 of them). Still two; but the target is now a number
instead of a hope.

## Niven picks the radius, and it is 1/√3 — where μ finally reads three

Everything that made the single-point attack hopeless was about the **unit
circle**, not about neighbourhoods. On a circle of radius `r`, two points are a
unit apart at the angle `θ` with `cos θ = 1 − 1/(2r²)`. A cycle inside that ring
needs `θ` to be a rational multiple of `π`, and `cos θ` is rational there, so by
**Niven's theorem** `cos θ ∈ {0, ±½, ±1}`:

| `cos θ` | `θ` | `r` | cycles |
|---|---|---|---|
| ½ | 60° | 1 | even only — **the unit circle** |
| 0 | 90° | 1/√2 | even only |
| −½ | **120°** | **1/√3** | **triangles** |
| −1 | 180° | ½ | degenerate |

Exactly one radius in the plane puts an **odd cycle** on a ring, and it is
`1/√3`, the circumradius of a unit triangle. That is why the number turns up in
every disjunction this project has built, and it is why the unit circle is a
dead end: `χ(N(p)) = 2` there always, in every graph, so a 2-coloured
neighbourhood exists locally whatever the rest of the graph does.

On the `1/√3` ring the local floor is **three**. Measured for the first time:

| graph | hubs tested | `μ₅` on the `1/√3` ring |
|---|---:|---|
| `five_247_c` (803) | 120 richest | **3** at every one |
| `five_247` (1139) | 120 richest | **3** at every one |

Every `μ` this project has measured before read 2. This is the first number
above the floor — and it is the *floor* that moved: from a blocked hub the
distance is two rungs, not three.

A blocked hub is also the **consumable** shape. If the ring about `h` shows all
five colours in every 5-colouring then in particular `h`'s own colour is on it,
so every 5-colouring gives `c(h) = c(v)` for some `v` at distance `1/√3` — and a
rotation by 120° about `h` carries that ring *to itself*, so every rotated copy
names a partner on the same ring, and two partners 120° apart are a unit apart.
That is the disjunctive spindle with the odd cycle the odd-cycle theorem
demands. Not there yet: scanning every vertex of the 803- and 1139-point graphs,
none is a ring hub — each can avoid its own `1/√3` ring, rings of up to 18
points and 4 072 internal unit edges included.

## Forcing a distance, and the pigeonhole that nearly passed for one

Every forcing test here had asked the strongest question — *is this pair
monochromatic in every 5-colouring?* — and the certificate pricing says why the
answer is always no. The weak question is a disjunction and costs one solve,
since forbidding a distance is just adding its pairs as edges:

```
H forces d at five colours   ⟺   χ(H; {1,d}) > 5
```

No single distance is forced on the 803-graph: all sixty of its richest classes
leave it 5-colourable, one with 3 500 extra edges. **Two are:**

```
χ( five_247_c ; { 1,  3/2 − √33/6,  7/6 − √33/6 } )  >  5
```

so every 5-colouring has a monochromatic pair at one of those two squared
distances. The second is exactly a distance the escape analysis had named, and
the two differ by `1/3`.

A first pass asked instead for the fewest individual **pairs**, called it `δ`
and got ten. That is pigeonhole, not strain: the ten pairs complete `K₆` on six
vertices that already carry five unit edges, and some six vertices of this graph
carry nine, so six pairs suffice in *any* unit-distance graph with a rich enough
vertex. Withdrawn. The distance-class version survives because **a two-distance
set in the plane has at most five points**, so a `{1,d}`-graph can never contain
`K₆`; three distances can (the regular hexagon realises `1, √3, 2`), so the
two-class result was checked — 8 793 edges, no 6-clique.

Restricting every candidate pair to those two classes makes the trap impossible
by inheritance, and the UNSAT core plus a greedy pass gives the narrowest
disjunction this project has: **133 specific pairs** (76 + 57) over 65 vertices.
Genuine, and too wide to consume — no vertex meets more than 11 of them, so no
rotation about a point can chain the conclusions.

## Closing a disjunction: the complete list, and the unit square

Rotating `m` copies of a graph about a hub `h` consumes a statement
`c(h) = c(v)` for `v ∈ S` of width `w` when every choice function forces two
named points a unit apart. There are exactly two ways to arrange that.

**By pigeonhole**, with `m > w` copies. The adversary picks which pair repeats,
so `2r·sin(kψ/2) = 1` must hold for every `k = 1 … m−1` at once, which needs
`sin(kψ/2)` constant. `m = 2` solves it at any radius — the ordinary spindle,
width 1, a forced pair. `m = 3` needs `sin(ψ/2) = sin ψ`, so `ψ = 120°` and
`r = 1/√3` exactly. `m ≥ 4` has no solution at all.

**By all-pairs clash**, with `m = 2` and `w = 2`. Demand instead that all four
cross pairs clash: `|v_s − ρv_s| = 1` forces `r₁ = r₂ = r`, the two cross
conditions force `cos(a₂−a₁+φ) = cos(φ−a₂+a₁)` so the partners are **antipodal**
about `h`, and substituting gives `1 + cos φ = 1 − cos φ`, hence `φ = 90°` and
`r = 1/√2`. **That is the unit square** — `h` its centre, the partners one
diagonal, their images the other, and the four clashing pairs are the square's
four sides. Checked exactly on `(0,0)`, `(1,1)`, `h = (½,½)`.

> If a vertex `h` of a unit-distance graph `G` centres a unit square whose
> diagonal `{v₁,v₂}` lies in `G`, and every 5-colouring gives `c(h) = c(v₁)` or
> `c(h) = c(v₂)`, then `G ∪ ρ₉₀(G)` has no 5-colouring.

Two copies where `1/√3` needs three, and the 90° rotation is *rational*, so the
field never grows. What it needs instead is a pair at distance `√2` — and **2 is
not a Loeschian number**, so no triangular-lattice carrier has one. Every
carrier here starts in the Eisenstein lattice, the spindle rotations preserve
norms, and `σ` divides them by three (`2 = 6/3` would need 6 Loeschian, which it
is not). Measured after one `σ` round on the 803-graph, 8 323 points: pairs at
`d² = 2`, **zero**; at `d² = 1/2`, **zero**; square centres, **zero**. Three
translates by a vector of length `√2` do supply them — every point of `G` then
centres a square — but the copies barely touch: 2 409 vertices with **169** edges
between them, for every in-field half-offset tried, and one exhibited colouring
frees 206 of the 803 triples outright.

So of the two closures only the `1/√3` one is native here. And both come down to
the same rung: two partners cover at most two colours, so `c(h)` is forced onto
them only if `c(N(h))` covers the other three — **`μ₅(N(h)) ≥ 3`**, rung one of
the original ladder, now known to be the bottleneck of *every* route rather than
of one of them.

## σ, and what the centre-closure could not build

`σ(x,y) = ((x − √11·y)/6, (√11·x + y)/6)` is exact over `ℚ(√3,√11)`, since
`cos θ₀ = √3/6` and `sin θ₀ = √33/6`. Two lines of algebra give
`|σu|² = (x²+y²)/3` and `|u − σu|² = x²+y²`: it lands every point on the circle
of `1/√3` times its radius while moving it by *exactly its radius*. Centred
anywhere, `σ_c(u) = c + σ(u−c)` therefore sits at `1/√3` from `c` and a unit
from `u` — a cross-ring edge, built rather than hoped for.

That is what the **centre-closure** could not do. Adjoining the centre of every
unit triangle saturates the 803-graph at 1 851 vertices (803 → 1363 → 1781 →
1839 → 1851, then nothing), with 10 312 pairs at `1/√3` and rings of up to 30
points — and it never helped, because a triangular lattice has only angles that
are multiples of 30° while `θ₀ ≈ 73.22°` is not one, so those rings had no edges
to the neighbourhood they were meant to squeeze. All 1 851 vertices escape their
own ring.

One `σ` round on the 803-graph gives 8 323 points, 49 987 edges, rings of up to
50 and **86 896** cross-ring triangles — thirteen times what it started with.
Still 5-colourable, still no ring hub, and `χ(N(h) ∪ ring) = 3` — as the
two-ring theorem requires, since every such configuration is a disjoint union of
copies of one graph. A single ring triangle is capped at 3 for a sharper reason:
a point of `N(h)` reaches the ring only at `φ ± θ₀`, and those two are
`2θ₀ = 146.44°` apart, never a multiple of 120°, so it has **at most one**
neighbour in any given triangle, keeps a list of two of its three colours, and
`N(h)` is 2-choosable.

## Exoo–Ismailescu rebuilt, and the denominator that the project filtered out

**A reduction.** Exoo and Ismailescu (arXiv 1909.13177, *Geombinatorics* 2020)
proved that every 5-colouring of the plane has two points of one colour at
distance 1 **or 2**. Their 426-vertex `{1,2}`-graph lives in this package's
field — vertices `[a,b,c,d] = (a√3/12 + b√11/12, c/12 + d√33/12)` — and
rebuilt from the paper's 23 points every count matches: `G` 205/966/423, `H`
214/1004/446 with its pair `A, B` (distance 5) monochromatic in every
5-colouring (checked: `H` plus `c(A) ≠ c(B)` is UNSAT), `K = H ∪ λ_A(H)`
426/2009/892 with `|BB'| = 1`, where `λ = (49 + 3√−11)/50`. So:

> one unit-distance graph with two points at distance 2 that no 5-colouring
> colours alike proves `χ(ℝ²) ≥ 6`

— every congruent copy would split every 2-pair, and a 5-colouring of the
plane would become a proper colouring of the `{1,2}`-graph. In the 803-graph,
though, distance 2 is *attractive* (`P(same) = 0.29` against 0.2 at random:
the tangency point is the pair's only common neighbour), no pair closer than 3
is forced apart, and the most repulsive distance is `2/√3` (0.09).

**A correction.** The residue-degree theorem assumes edge vectors **integral
at 5**, and the summary above ("a multiquadratic unit-distance graph has a
coset 5-colouring") dropped that hypothesis; an earlier note even filtered
generators like `(1 + 3√−11)/10` out as bookkeeping. On the module the edge
vectors actually generate, a denominator of 5 genuinely blocks: in `ℚ(√−11)`
the prime 5 splits into two primes swapped by conjugation, `λ` has valuations
`±2` there, and `λ + λ̄ = 49/25` puts `e/25` in the module beside `e`.

| graph | coset colouring mod 5 |
|---|---|
| 803-graph | exists (1 728 admissible functionals) |
| E–I's `H`, unit edges | exists |
| E–I's `K = H ∪ λ_A(H)`, unit edges | **none** — an edge vector lies in `5M` |
| `803 ∪ λ(803)` | **none**; none mod 2, 3, 4; no periodic 5-colouring found through ℤ/6…12, 20, 25, 50, 125 |

So the Moser field is **not** closed to a sixth colour. The Moser rotation's
denominator 6 kills the coset colourings mod 2 and 3; de Grey's closing
rotation (`cos 31/32`) has denominator `2⁵`; the step to six needs a 5.

**Where a forced pair can live.** A coset colouring colours `u, v` alike iff
`ψ(u − v) = 0`. Enumerating all `5⁸` functionals on the rank-8 edge modules,
the admissible ones span the whole dual in both the 803-graph and the tight
4159-graph, so their common kernel is exactly `5M`: **every pair whose
difference is not five times a module element is split by an explicit coset
colouring**, and no growth along the graph's own directions can force it —
the one-line reason every forced-same hunt at five colours here came back
empty. What survives is `u − v = 5e`, distance 5 along a unit direction:
precisely Exoo and Ismailescu's pair, closed by precisely their rotation `λ`,
whose 5 in the denominator lets the union escape the coset colourings. In this
field their construction is the only shape a forced-pair spindle to six can
take. (The tight graph's 24 such pairs are all split by ordinary colourings.)

**And a gate for pairs.** Colourings through larger quotients *can* split a
`5M` pair. Exoo and Ismailescu's coordinate module holds exactly 30 unit
vectors (rank 4); enumerating every `ψ : M → ℤ/n` nonzero on all of them, the
Cayley graphs over ℤ/10, 15, 20, 25, 30, 40 and 50 all carry 5-colourings that
split a `5e` pair — and `ψ = (1,5,3,6)` into ℤ/10 splits *their own* `A, B`,
colouring every unit-distance graph on the module. Their forcing lives
entirely in the 446 two-edges. The 803-graph's module fails the same way
(ℤ/10, 20, 50). So:

> a pair `(A, A+5e)` can be forced by unit distances on a module `M` only if
> no finite quotient `ψ : M → G`, nonzero on every unit vector, has a
> 5-colouring of `Cay(G, ψ(units))` with `c(0) ≠ c(ψ(5e))` — the **pair
> gate**, to a forced pair what blocking is to a sixth colour.

**The ladder, and what it says the next rung is.** A pair `u, u + ke` (`e` a
unit step) lies in `kM`, so every coset `k`-colouring colours it alike; the
rotation closing distance `k` has `cos = 1 − 1/(2k²)` and denominator `2k²`,
which carries every prime of `k`:

| k | pair | `4k²−1` | closing rotation | used by |
|---|---|---|---|---|
| 2 | `2e` | 15 | `(7 + √−15)/8` | de Grey's `Sb` |
| 4 | `4e` | 63 = 9·7 | `(31 + 3√−7)/32` | de Grey's last step, `(±2, 0)` |
| 5 | `5e` | 99 = 9·11 | `(49 + 3√−11)/50` | Exoo–Ismailescu |

At `k = 5` the rotation lives in the Moser field with no new square root.

**The apart gate, and one surviving direction.** Mirror of the pair gate: a
`2e` pair can be forced *apart* only if no periodic 5-colouring keeps it alike.
On E–I's module ℤ/4 keeps every `2e` pair alike — so neither half of a
unit-distance version of their proof can live there. On the 803-graph's module
the pair gate falls in all 31 directions (ℤ/10, ℤ/15) and the apart gate in 30
at once; the `√247` edge `e = (−3/16, √247/16)`, which lies in `8M` so that
every quotient with a 2-part of order at most 16 is blind to `2e`, held out
through ℤ/4…25 — and then fell to ℤ/15 (and 30, 35, …, 60). *(Corrected: it
was first reported here as the survivor.)*

**Why one module is never enough.** Pairs no coset colouring keeps alike come in
whole distance classes on the 803-graph (`d² = 7/3, 1/9, 4/9, 19/9, 4, …`), but
the *same* coset colouring splits all of them at once: inside one integral
multiquadratic module, gadgets for any set of distances can never combine to
six. The step out needs a 5 in a denominator — and Exoo–Ismailescu's `K`
supplies it, so a distance-2 gadget in an *integral* module would still finish
the proof. That gadget is what the growth runs are now hunting, along `√247`
in the 803 module and on the blocked `803 ∪ λ(803)`, with
`scripts/verify_gadget.py` waiting for any UNSAT.

**Twisted coset colourings.** `c(p) = ψ(p) + t·⌊φ(p)/L⌋ (mod 5)`, with `ψ` an
admissible coset colouring and `φ` any integer functional on the edge module:
a unit step moves the level by at most one, so `c` is proper on every graph
with the module's directions exactly when the class `{u : ψ(u) = t}` lies in the
half-space `φ ≥ 0` — one LP, by Farkas. It is neither periodic nor a coset
colouring, and it is what the gates could not see: it **splits** `5e` pairs and,
with `t = −2ψ(e)`, **keeps `2e` pairs alike**. On the 803-module all 31
directions are refuted for both; on Exoo–Ismailescu's, all 15. Built
explicitly on the gadget search's own grown graph (2 185 points, still on the
same 31 directions): **0 improper edges of 12 883, and `c(a) = c(b)`**. No
distance-2 gadget and no forced `5e` pair can live on these modules at any size;
the integral searches were stopped. What survives is a module with **no**
admissible `ψ` — a 5 in a denominator, as in `803 ∪ λ(803)`, where the search
continues — or one whose directions are so rich that every class positively
spans.

**Credit.** Homomorphic ("coset") colourings as an obstruction are Polymath16's:
Philip Gibbs showed in 2018 that `ℤ[ω₁,ω₃,ω₄]` and `ℤ[ω₁,ω₃,ω₄,ω₇]` have
homomorphic 5-colourings, so no 6-chromatic unit-distance graph lies in either
ring (summarised in A. P. Goucher's *cp4space* post "Royal Wedding and
Polymath16"). What this package adds on top — as far as a search of the public
record shows, which is not a guarantee — is the integrality-at-5 criterion and
the residue-degree theorem, the escape through a 5 in a denominator and its
identification with Exoo–Ismailescu's rotation, the `5M` kernel and the spindle
ladder, the pair and apart gates, and the twisted coset colourings.

## κ, the rotation every coset colouring is blind to

The last paragraph left one way to reopen an integral module: directions so
rich that every class `{u : ψ(u) = t}` positively spans. One rotation turns
out to supply that.

`ρ₇ = (1 + 4√−3)/7 = (2 + √−3)/(2 − √−3)` is the rotation of `ℚ(√−3)` at the
prime 7. Polymath16's `ω₇ = (13 + 3√−3)/14`, the chord-1 turn at radius `√7`,
is `ω⁻¹ρ₇`. Mod 5 we have `1/7 = 3`, so `ρ₇ = 3(8ω − 3) = 1 − ω = ω⁻¹`. Hence

    κ = ω·ρ₇ = ω²·ω₇ = (−11 + 5√−3)/14,        κ − 1 = 5·(ω − 3)/7

is an irrational rotation (`cos = −11/14`, about 141.8°, not a root of unity)
that is **congruent to 1 mod 5**. Every homomorphism `ψ : M → ℤ/5` therefore
has `ψ(κx) = ψ(x)` whenever `(ω − 3)x/7` lies in `M`.

**The check.** `five_rho7` is the graph `five_247_c` together with its `ρ₇`
and `ρ₇⁻¹` images about its densest vertex: rank 8, 93 directions and 960
admissible `ψ`.
- In 120 of its 186 unit vectors `u`, `κu` is again a unit vector.
- `ψ(κu) = ψ(u)` in all **115 200 of 115 200** cases `(ψ, u)` (`scripts/kappa_check.py`).
  In fact `κu − u ∈ 5M` for each of the 120, whatever `ψ` is (`tests/test_kappa.py`).
- Neither `ω` nor `ρ₇` alone is even scalar on a single `ψ`. Only the
  product is invisible.

**Why that kills the twisted colourings.** A twisted colouring needs a real
functional `φ ≥ 0` on a class `D_t`. Suppose `D_t` were κ-invariant, as in any
`ℤ[ω, 1/7]`-module. Then the cone of such `φ` would be invariant under a
rotation that turns every complex embedding by an irrational angle. The Haar
average of an orbit is 0, so the cone contains the orbit's span, and `φ`
vanishes on `D_t`. Once `D_t` spans, `φ = 0`.

A finite module is only partly κ-stable, so on `five_rho7` this is checked
rather than assumed:
- **Apart gate:** there are exact rational Farkas certificates
  `−e ∈ cone(D_{−2ψ(e)})` in **all 178 560 cases** (93 directions × 960 `ψ` ×
  2 orientations, `scripts/farkas.py`).
- **Every `t`:** an LP sweep finds no twisted colouring in any direction, for
  either gate. This part was checked in floating point, not with exact
  certificates.

**Everything cheap we tried is a coset colouring there.**
- **Periodic apart gate** through `ℤ/n`, for `n = 10, 12, 15, 16, 20, 25, 30,
  40, 50`:
  - The search is exhaustive up to 300 000 `ψ` and sampled beyond that.
  - 5-colourable quotients appear only for the `n` divisible by 5, about 750
    of them each, and they are the coset colourings again.
  - None keeps a `2e` pair alike.
- **Full quotients `M/qM`** do not help either (`scripts/quotgate.py`,
  `scripts/unitsinqm.py`):
  - A unit vector lies in `qM` for `q = 2, 3, 4, 7, 8`. The unit contents are
    3, 7, 8, 21 and 56.
  - So no 2M-, 3M-, 4M-, 7M- or 8M-periodic colouring exists at all.

Coset colourings split every `2e` pair and join every `5M` pair, which is
exactly what a distance-2 gadget or a forced pair needs. So `five_rho7` is the
first module here where neither route is refuted by any colouring we tried.
That is not a proof. Exotic colourings are not excluded, and only a finite
UNSAT certificate would settle the question.

Two searches now run there:
- the gadget, with `a, a + 2e` forced apart;
- the forced pair, with `a, a + 5e` forced alike.

**Credit, again.** `ρ₇` is Polymath16's `ω₇` up to a sixth root of unity, and
`five_rho7` lies in their family `ℤ[ω₁, ω₇, …]`. That family has homomorphic
5-colourings, which is why only gadgets and forced pairs are left to hunt. The
congruence `κ ≡ 1 (mod 5)` and its use against the twisted colourings are, as
far as we know, new here. Polymath16's third thread
(D. Mixon's blog, 2018-05-01, "Is 6-chromatic within reach?") asked whether
`ℤ[ω₁,ω₃,ω₄]` admits a homomorphic 5-colouring. We found no discussion in the
public record of whether *every* 5-colouring of such a ring must be
homomorphic, and none of strip colourings or of rotations `≡ 1 (mod 5)`. The
rigidity theorems below are, to our knowledge, new. That is a search result,
not a guarantee.

**Any pair, not one pair.** The growth scripts ask about a single chosen pair.
But **any** non-adjacent pair forced alike proves `χ ≥ 6`: chain translated
copies until the gap is at least ½, then close with the spindle rotation whose
chord at that radius is 1. Likewise, any pair at distance 2 forced apart proves
`χ ≥ 6` through Exoo–Ismailescu.

`scripts/backbone.py` asks about all pairs of a grown graph at once:
- it filters with SAT colourings in random vertex order, plus Kempe chains
  (a pair survives only if no single Kempe swap can split it, or join it);
- it then settles the survivors with one incremental disjunctive SAT query:
  "some survivor breaks".

### Every other structured colouring we could think of, on both modules

**The twisted colourings were periodic after all, through a non-cyclic quotient.**
`ψ + t⌊φ/L⌋` repeats when `φ` moves by `5L`, so it factors through
`ℤ/5L × ℤ/5`. That quotient is not cyclic, which is why the `ℤ/n` gates never
saw these colourings.

The **product gate** (`scripts/prodgate.py`) works as follows:
- It samples a homomorphism `χ : M → ℤ/n₁ × … × ℤ/n_k`, often with one factor
  an admissible `ψ`.
- It looks for **any** proper 5-colouring of `Cay(A, χ(U))` that joins a `2e`
  pair or splits a `5e` pair, not only staircases.

On `five_rho7` it drew 4 000 samples of each of:
- `ℤ/5 × ℤ/5 × ℤ/5`;
- `ℤ/5 × ℤ/10`, `ℤ/5 × ℤ/15`, `ℤ/5 × ℤ/20`, `ℤ/5 × ℤ/25`;
- `ℤ/5 × ℤ/5 × ℤ/2` and `ℤ/5 × ℤ/5 × ℤ/3`.

Every sampled quotient is 5-colourable, and **none refutes a direction**. The
cyclic pair gate (`ℤ/10 … ℤ/50`) has finished too: all 93 directions are open.
*(That gate sampled homomorphisms; its verdicts for `n ≥ 10` are withdrawn as
evidence in "The circular gate: colourings through a real character", below.)*

**Kempe swaps of coset colourings are trivial.** In `ψ + k`, take the Kempe
component of `x` in colours `α` and `α + δ`. It is `x + L ∪ x + p₀ + L`, with
`L = ⟨p − p′ : ψ(p) = ψ(p′) = δ⟩`. A swap can join a `2e` pair or split a `5e`
pair only if `[ker ψ : L] > 1` (`scripts/kempegate.py`). That index is 1 for
every admissible `ψ` and every `δ`:
- on `five_rho7`, 3 840 of 3 840 cases;
- on `five_247_c`, 6 912 of 6 912 cases.

So a swap only relabels a whole coset.

**The blocked module has no known colouring at all.** In `803 ∪ λ(803)` some
unit vectors lie in `2M`, `3M`, `4M`, `5M`, `8M` and `15M`; the 5 is the
denominator of `λ`. The sampled searches found no 5-colourable periodic
colouring:
- through `ℤ/n` for `n = 6 … 25`;
- through `ℤ/2 × ℤ/2`, `ℤ/3 × ℤ/3`, `ℤ/4 × ℤ/4`, `ℤ/6 × ℤ/6`, `ℤ/7 × ℤ/7`,
  `ℤ/3 × ℤ/9`, `(ℤ/2)³`, `(ℤ/3)³`, `(ℤ/2)⁴` and three mixed products.

Most of these quotients are not even loopless. Whether the unit-distance graph
on that module is 5-colourable at all is **open**; if it is not, it already
contains a finite 6-chromatic graph. A plain growth runs there, beside the
gadget search.

**Local search first.** `scripts/grow_ls2.py` repairs the previous colouring
with a small C tabu search (`scripts/tabucol.c`) and calls the CDCL solver only
when that fails. The pool stores only indices, which uses a third of the
memory.
- **Speed:** growth runs about fifty times faster than with CDCL alone. On
  `five_rho7` the gadget search reached 6 600 points in 36 seconds, where the
  CDCL-only run needed 21 minutes to reach 5 900.
- **Where the tabu search gives out:** about 6 600 points for the gadget and
  10 200 for the forced pair. From there on every step is a CDCL call, and
  that is where an UNSAT would show up.

## Exoo–Ismailescu's graph lives inside our modules

Their 30 unit vectors, turned by 150°, are all unit vectors of `five_247_c`,
and therefore also of `five_rho7` and of the blocked `803 ∪ λ(803)`.

- **`H` inside `five_rho7`.** Their `H` (214 points, 1 004 unit edges, 446
  two-edges) is turned by 150° and placed with `A` at `five_rho7`'s densest
  vertex. It then lies in `five_rho7`'s module (`scripts/mk_kseed.py`).
- **`K` inside the λ-closure.** `K = H ∪ λ_A(H)` lies in
  `five_rho7 ∪ λ(five_rho7)`: 426 points, `|BB′|² = 1`, 892 two-edges.
- **Re-verified in place.** `H` with its two-edges and `c(A) ≠ c(B)` is UNSAT
  for cadical, glucose and minisat.

On `five_rho7` no colouring we tried splits a `5e` pair, so E–I's pair
`A, A + 5e` is an open target there. A unit-distance graph in `five_rho7`
forcing `c(A) = c(B)` would close with `λ` into a **6-chromatic unit-distance
graph**.

**The skeleton search** (`scripts/grow_kw.py`) starts from `five_rho7 ∪ H`. A
two-phase tabu search (`scripts/tabu2.c`) looks for a colouring:
1. First it finds a proper colouring with `c(A) ≠ c(B)`.
2. Then, without breaking a unit edge, it reduces the number of **alike**
   two-edges as far as it can.

Rainbow points are inserted next to the alike two-edges that remain. The count
of alike two-edges is a progress measure. Its true minimum can only rise as the
graph grows; the tabu search gives an upper bound, not the exact minimum.

| points | alike two-edges |
|---|---|
| 2 606 | 26 |
| 2 806 | 39 |
| 3 006 | 47 |
| 3 206 | 50 |

**Two sobering measurements.**
- **Finite-scale rigidity is invisible.** Colour a graph by tabu search and
  compare it with the best coset colouring (`scripts/rigid.py`,
  `scripts/cosetfit.py`). The share of matching vertices is near chance, which
  is about 20–25%:
  - `five_rho7`: 24%;
  - the vertex-critical 803-graph: 27–30%;
  - a grown gadget graph of 10 141 points: 22%.

  So the coset colourings may be the only structured colourings of the infinite
  module graph, but finite graphs of these sizes do not feel them at all.
- **Greed is weak.** Pointed at a problem whose answer is known (E–I's
  two-distance forcing, 214 points), the greedy growth had not found it by 344
  points. At that size a single SAT call already needed 2.4 million conflicts.

  Structure beats greed, and the skeleton search is the attempt to give the
  growth some.

### Coarse rigidity, exactly

A twisted colouring needs a functional `φ ≠ 0` with `φ ≥ 0` on a class
`D_t = {u : ψ(u) = t}`. **Stiemke's lemma** says no such `φ` exists iff `D_t`
spans and has a strictly positive linear dependency.

`scripts/stiemke.py` finds such a dependency and proves it exactly:
1. An LP finds one.
2. All coefficients but a basis are rounded to rationals.
3. The basis coefficients are then solved **exactly**.
4. The identity `Σ λ_u u = 0`, with every `λ_u > 0`, is checked in the field
   coordinates.

| module | admissible `ψ` | `(ψ, t)` with an exact certificate |
|---|---|---|
| `five_rho7` (93 directions) | 960 | **3 840 of 3 840** |
| `five_247_c` (31 directions) | 1 728 | 1 664 of 6 912; the other 5 248 lie in a half-space |

So on `five_rho7` there is no twisted colouring at all, now exactly and not only
by the LP sweep. `ρ₇` is precisely what makes the difference.

**Theorem (coarse rigidity).** Call a 5-colouring of the unit-distance graph on
`five_rho7`'s module *coarse* if two things hold:
- `M ⊗ ℝ = ℝ⁸` is cut into polyhedral cells whose faces are all much larger
  than a unit step;
- on each cell `P` the colouring is `ψ_P + k_P`, with `ψ_P` admissible.

Then every coarse colouring is a coset colouring.

*Proof.* Look at a facet `F` between two cells.
1. Suppose `ψ_P` and `ψ_Q` differ. Their difference can be constant along the
   lattice points next to `F` only when:
   - `F` is rational, `F = {φ = 0}`, and
   - `ψ_Q − ψ_P = λφ`.

   In that case take a unit `u` with `φ(u) = s`. Crossing from level `−j` to
   level `s − j` changes the colour by `ψ_P(u) + δ + λ(s − j)`. Once `s ≥ 5`
   this runs through every residue, so some `j` gives a conflict. And every
   nonzero integer functional takes a value of at least 7 on some unit: none has
   `|φ(u)| ≤ 6` on all 186 units (Fincke–Pohst on the LLL-reduced value
   lattice).
2. So `ψ_P = ψ_Q`, and the colour jumps by some `δ ≠ 0`. Then any unit of
   `D_{−δ}` that crosses `F` is a conflict. Such a unit exists because
   `D_{−δ}` positively spans (the certificates).

Hence no facet carries a jump, and a single `(ψ, k)` covers the whole module. ∎

**What it does not say.** A colouring can still fail to be a coset colouring in
two ways:
- its interfaces are *thick*, a slab where the colouring looks nothing like
  `ψ + k`;
- it has no large-scale structure at all.

The 1-D wall gate looked for the first kind (`scripts/wallgate.py`):
- It searched along the 24 shortest integer functionals, with values up to 14
  on the units, for every admissible `ψ`, in windows 161 levels wide.
- No window colouring joins a `2e` pair; 12 functionals were checked before
  the time limit.
- None splits a `5e` pair; 8 functionals were checked.

### Rigidity propagates

**Theorem.** Let `ψ` be admissible on a module `M`, and suppose every class
`D_t = {u : ψ(u) = t}`, `t = 1…4`, positively spans `M ⊗ ℝ`. (For `five_rho7`,
that is exactly the 3 840 certificates above.) Suppose a proper 5-colouring
`c` agrees with `ψ + k` on some half-space `{φ < a}`. Then `c = ψ + k` on **all**
of `M`.

*Proof.* Let `δ₀ = min_t max_{u ∈ D_t} (−φ(u))`. It is positive, because a class
that positively spans contains some `u` with `φ(u) < 0`. Suppose `c` is already
known on `{φ < a + mδ₀}`, and take `x` with `φ(x) < a + (m + 1)δ₀`. For each `t`,
pick `u_t ∈ D_t` with `φ(u_t) ≤ −δ₀`. Then `x + u_t` lies in the known region and
has colour `ψ(x) + t + k`. Since `x` is adjacent to all four, the only colour
left for `x` is `ψ(x) + k`. Induct on `m`. ∎

**The ball version.** `M` is a lattice in `M ⊗ ℝ = ℝ⁸`, so a ball contains only
finitely many of its points. The inradius of `conv(D_t)` about 0 has a positive
minimum over all `(ψ, t)`, and the same induction runs outward from any
sufficiently large ball: if `c = ψ + k` on `B(z, R) ∩ M` with `R ≥ R₀`, then
`c = ψ + k` everywhere.

**Why it matters.** Coset colourings are **infectious**. They cannot sit next to
anything else, across a sharp wall or a thick one: coarse rigidity is just the
half-space case. So a 5-colouring of the `ρ₇` module that is not a coset
colouring must be *nowhere locally coset*: it disagrees with every coset
colouring on every ball of radius `R₀`.

Whether such colourings exist is exactly the question that remains. If none
does, every `5M` pair is forced alike and every `2e` pair is forced apart, and
`χ(ℝ²) ≥ 6` follows by the λ-closure.

On the 803 module the hypothesis fails for 5 248 of 6 912 classes. There the
twisted colourings are precisely the colourings that are one coset colouring on
a half-space and another beyond it.

**The scale, measured.** The balls here are balls of ℝ⁸, so they hold about
`r⁸` points. We coloured the complete combinatorial 2-ball of `five_rho7`
(every point two unit steps from a vertex: 17 305 points, 68 796 edges) by tabu
search (`scripts/ball2.py`). Its best coset fit is 22.8%, which is chance.

So nothing near that size is rigid. The propagation needs balls much larger
than anything a solver can hold, which is why every finite graph so far has
nowhere-coset colourings and forces nothing.

**How far away is that?** The propagation step needs a unit of every class
pointing back by at least the inradius of `conv(D_t)`.

In the trace form every unit has the same length, so `U` sits on a sphere in
ℝ⁸. On 160 sampled classes (qhull), that inradius is:
- 0.057 of the unit radius at worst;
- 0.092 at the median.

So the induction needs a starting ball of about **nine unit steps**. A ball of
ℝ⁸ that large holds astronomically many lattice points; the module even
contains vectors as short as `u/56`.

Hoffman's bound gives no shortcut. The mod-5 quotient `Cay(F₅⁸, U)` has least
eigenvalue −64.58, not `−d/4 = −46.5`, so it only bounds the independence ratio
by 0.258, not by 1/5.

The rigidity is real, but it acts far beyond what a solver can hold. A finite
gadget in this module, if one exists, has to come from a cheaper mechanism.

## Periodic through an ideal, and the weakest hypothesis that suffices

**The module is a ℤ[ω]-module, with more unit vectors than the graph uses.** The
186 edge directions of `five_rho7` are not closed under the 60° turn. Turning
them adds 12 more unit vectors, and all 12 lie in the module (exact lattice
test), so the module holds at least **198** unit vectors. All 960 admissible
`ψ` stay nonzero on the new ones. Enumerating every unit vector is out of reach:
the trace form has minimum about 0.0003, so Fincke–Pohst would visit about 10¹²
lattice points.

**Periodic through a small ideal, and why it proves little.** Because the
module is a ℤ[ω]-module, `αM` is a period lattice for every `α = a + bω`, of
index `N(α)⁴`, and `scripts/idealquot.py` asks kissat for a 5-colouring of
`Cay(M/αM, U)`. For `α = 3 + ω, 4 − ω` (norm 13) and `3 + 2ω, 2 + 3ω` (norm 19)
there is none, on `five_rho7` and on its `λ`-closure. **But the reason is
trivial.**
- The UNSAT core of the norm-13 torus has **15 vertices and 75 edges**
  (`scripts/torecore.py`). It is a small, dense graph that exists only because
  the short period folds far-apart points of the module together. It does not
  lift back to the module: 53 of its 75 edges wrap around the torus.
- The pair queries on `M/(ker ψ ∩ αM)` (`scripts/idealquot2.py`, 30 queries
  UNSAT) are artifacts in the same way. The split of `(0, 5e)` is already
  impossible on the radius-1 torus ball around the pair, about 385 vertices.
- The twisted-ideal family (`scripts/twistquot.py`) and the earlier small
  cyclic and product gates are exposed to the same folding.

These tests say little about rigidity. A periodic test only means something
when the period is long compared with the unit steps.

**Unbiased colourings do not feel the rigidity.** `scripts/ballr.py` builds the
complete combinatorial 2-ball in exact lattice coordinates (17 305 points) and
colours it by tabu search. For each of the 181 centres with nearly all their
neighbours present, it compares pairs `x + u, x + v`. The pairs with
`u − v ∈ 5M`, which every coset colouring colours alike, are alike **25.6%** of
the time. All other pairs are alike **25.6%** of the time. The grown skeleton
graphs of 3 k to 12 k points are worse still: their colourings split the `5M`
pairs more often than chance (15% alike against 30%), because the growth's own
colouring search is built to split things.

**The hypothesis can be weakened to one about measures.** Here is the precise
statement that would finish the proof. Let `M₁` be the `ρ₇`-module, `e` one of
its unit directions, and `λ` Exoo–Ismailescu's rotation, with `|5e − 5λe| = 1`.

> **Theorem.** Suppose every `M₁`-translation-invariant probability measure on
> proper 5-colourings of `Γ(M₁)` satisfies `c(0) = c(5e)` almost surely. Then
> `Γ(M₁ + λM₁)` is not 5-colourable, and so `χ(ℝ²) ≥ 6`.

*Proof.*
1. Let `c` be a 5-colouring of `Γ(M′)`, where `M′ = M₁ + λM₁`. Averaging its
   translates over Følner boxes of `M′ ≅ ℤ⁸` gives an `M′`-invariant measure
   `ν` on proper colourings.
2. Restricted to `M₁`, `ν` is `M₁`-invariant, so `c(0) = c(5e)` holds
   `ν`-almost surely.
3. Pushed forward by `c ↦ (y ↦ c(λy))`, `ν` is again `M₁`-invariant. A
   translation by `m` becomes a translation by `λm ∈ M′`. So
   `c(0) = c(5λe)` also holds `ν`-almost surely.
4. Hence `c(5e) = c(5λe)` holds `ν`-almost surely. But `5e − 5λe` is a unit
   vector of `M′`, so no proper colouring does this. ∎

So even colourings that are not coset colourings are harmless, provided they
split `5e` pairs only on a set of density zero.

**Why this is hard, measured against a known open problem.** Suppose that
every 5-colouring of `Γ(M)` splits every pair `x, x + m` with `m ∈ u₀ + 5M`.
Coset colourings do exactly this. Then no *measurable* 5-colouring `f` of the
plane can be proper along the finitely many unit directions of `M`.

*Proof.*
1. The coset `u₀ + 5M` is dense in the plane, so it contains vectors `mⱼ → 0`.
2. For almost every offset `y`, `m ↦ f(y + m)` is a proper colouring of
   `Γ(M)`, so `f(y + mⱼ) ≠ f(y)`.
3. Continuity of translation in `L¹` says the opposite, on a set of full
   measure. ∎

So the rigidity of any finite-direction module would already imply that the
**measurable** chromatic number of the plane is at least 6, which is open. *[9 October 2026: no longer open;
it follows from OpenAI's proof that χ(ℝ²) ≥ 6.]*
Conversely, a measurable 5-colouring along a module's directions would refute
its rigidity. The torus gate searched for pixelated ones along the 803
directions and found none.

**The blocked growth's colouring, looked at directly.** The plain growth on
`803 ∪ λ(803)` ran out of rainbow points: the colouring extends to every
candidate point without a conflict. We checked whether that colouring hides a
period (`scripts/periodfind.py`, `scripts/quot2d.py`).
- Of 1 890 translations `u ± v`, `ku`, the best leaves colours unchanged
  **87%** of the time. The median is 46%, against about 20% by chance.
- The 42 best translations span a rank-6 lattice `N`. But `N` contains 60 unit
  vectors, so no colouring factors through `M/N`.
- The colour classes show no regions in the plane, nor in any of the three
  conjugate planes.

The colouring is strongly organised, but not along anything we can name.


## The circular gate: colourings through a real character

A **circular colouring** is `c(x) = ⌊5·frac(φ(x))⌋`, for a character
`φ ∈ Hom(M, ℝ/ℤ)`. It is proper exactly when `frac(φ(u)) ∈ [1/5, 4/5]` for
every unit vector `u`: a shift by at least a fifth, and at most four fifths,
always changes the fifth of the circle a point lies in, even at the boundary.

Coset colourings are the special case `φ = ψ/5`. So the **feasible region**

    F(M) = { φ ∈ Hom(M, ℝ/ℤ) = T^r : frac(φ(u)) ∈ [1/5, 4/5] for all u ∈ U }

contains every coset colouring as a 5-torsion point. By the Stiemke
certificates those points are isolated, but `F(M)` can have other points.
- A point of `F(M)` with rational coordinates gives a periodic colouring
  through a cyclic quotient `ℤ/q`.
- An interior point gives irrational `φ` nearby, and so quasi-periodic
  colourings.

`scripts/circgate.py` maximises the least slack
`s = min_u dist(frac(φ(u)), outside [1/5, 4/5])` as a MILP (HiGHS). Its
variables are `φ`, one integer `n_u` per direction, and `s`.
`scripts/circverify.py` then re-checks a solution in exact rational
arithmetic: first on all unit vectors, then on every edge of a grown graph.

| module | result |
|---|---|
| the 803-graph, **4** colours (sanity) | infeasible, as it must be for a 5-chromatic graph |
| E–I's `H` | `φ` of order 4, slack 0.05, and it splits their pair |
| blocked `803 ∪ λ(803)` (144 units) | **slack 387/31250 > 0**. The graph grown there, 46 496 points and 453 731 edges, is coloured with **0** monochromatic edges |
| `five_rho7` (198 units) | **a non-coset `φ` of order 280**, slack 0. It colours the 12 226-point skeleton graph with 0 monochromatic edges, and `φ(5e) = 96`, so it colours Exoo–Ismailescu's pair **alike** |

Explicitly, in the LLL basis of `circgate.py`,

    φ = (11/20, 9/20, 39/56, 9/140, 1/5, 3/4, 69/280, 0).

`5φ` is not integral, so this is not a coset colouring: it is periodic through
`ℤ/280`, a modulus the cyclic gates, which stopped at 50, never reached.

**What this changes.**
1. **The blocked module was never a candidate.** A circular colouring 5-colours
   every graph along its directions. This is why its growth ran out of pressure,
   and why its colouring agreed with itself under small translations.
2. **The rigidity conjecture, in its strong form, is false.** `five_rho7` has a
   5-colouring that is not a coset colouring. The propagation theorem stands:
   this colouring is nowhere locally coset, exactly as the theorem requires.
3. **And the Exoo–Ismailescu pair does not survive a small move.** The order-280
   colouring colours `(A, A + 5e)` alike. It is not isolated in `F(M)`, though:
   the units tight at it have rank 7, and the local cone contains
   `θ = (0, 0, −1, 1, 0, 0, 1, −1)`. The moved character

       φ′ = φ + θ/300 = (11/20, 9/20, 2911/4200, 71/1050, 1/5, 3/4, 1049/4200, −1/300)

   keeps every one of the 198 units in `[1/5, 4/5]`, with exact slack 0. It
   colours the 12 226-point skeleton graph (`five_rho7 ∪ H`, grown) with **0**
   monochromatic edges, and `φ′(5e) = 1927/20`, so `frac = 7/20`. It therefore
   gives **`c(A) ≠ c(B)` on every translate of the pair.**
   - **No unit-distance graph inside the `ρ₇` module can force Exoo–Ismailescu's
     pair.** The skeleton search there was futile, and it has been stopped.
   - The measure hypothesis of the closure theorem fails too.
   - Neither the order-280 character nor `φ′` extends to the `λ`-closure: none of
     the 390 625 extensions is proper (`scripts/circextend.py`). Whether the
     `λ`-closure has any circular colouring at all is the MILP still running.

**A necessary condition, stronger than blocking.** Every unit-distance graph
whose edge module `M` has `F(M) ≠ ∅` is 5-colourable. So a 6-chromatic graph
needs a module with **no homomorphic circular 5-colouring**. No such module has
been found yet.

By compactness, the condition also bears on the other side of the problem. The
characters of the plane, seen as a discrete group, form a compact group, and
characters of a subgroup extend to the whole group. So: *if every finite set
of unit vectors admits a character with all values in `[1/5, 4/5]`, then the
plane has a homomorphic 5-colouring and `χ(ℝ²) = 5`.* A single finite set of
unit vectors with `F = ∅` is therefore a necessary first step toward six, and a
test that the upper bound 5 must also pass.

### The `λ`-closure against the circular gate

**Its unit set had been under-counted.** For every unit `e` of `M₁`,
`w_e = 5(1 − λ)e = 5e − 5λe` is a unit vector of `M′ = M₁ + λM₁`. These are
exactly the edges Exoo–Ismailescu's argument uses. The grown graphs had
carried only 420 unit vectors. The module has at least **594**: 198 of `M₁`,
198 of `λM₁` and 198 `w_e` (`scripts/lamclosure_units.py`). Among the 15 430
grown points the missing directions add only 59 edges. Even so, the growth was
restarted on the full set of 594 directions (`data/rho7_lamfull_kw1.json`).

**What a circular colouring of `M′` would have to look like.** Let
`φ = φ′|M₁` and `φ̃ = φ′∘λ|M₁`. The `w_e` force

    χ = 5(φ − φ̃)  ∈  F(M₁)

on top of `φ, φ̃ ∈ F(M₁)`.
- **Neither restriction can be a coset colouring.** If `φ = ψ/5`, then
  `χ ≡ −5φ̃`, so `φ̃` and `5φ̃` would both be circular colourings of `M₁`. The
  MILP with the multiples `{u, 5u}` of every unit is **infeasible**
  (`MULT=1,5 scripts/circgate.py`, HiGHS, 25 min). The same holds with `φ` and
  `φ̃` exchanged.
- **The one non-coset cell we know does not extend.** The cell of `F(M₁)` around
  the order-280 point is a short segment in the direction `θ`: 9 vertices, and
  every coordinate varies by at most 0.009. We tested 200 samples along it, each
  with all 390 625 extensions to the 420-unit closure. None is proper; the best
  slack is −0.14 (`scripts/cellsample.py`).

The complete answer, whether `F(M′) = ∅` on all 594 units, is the MILP still
running.

**A second non-coset colouring, and a correction to the old cyclic gates.** At
`Q = 280`, CP-SAT (`scripts/circsat.py`, the circular gate as a pure integer
model, `φ = y/Q`) found in 47 seconds

    φ₂₀ = (3/10, 13/20, 3/5, 1/20, 1/5, 3/4, 0, 1/4),

a character of order 20. The exact check shows:
- every unit lies in `[1/5, 4/5]`;
- the 12 226-point skeleton graph is coloured with 0 monochromatic edges;
- `frac(φ₂₀(5e)) = 1/4`, so it too splits Exoo–Ismailescu's pair on every
  translate.

It is periodic through `ℤ/20`, a quotient the old cyclic pair gate reported as
refuting nothing. That gate **sampled** homomorphisms `M → ℤ/n`, and there are
`20⁸ ≈ 2.6·10¹⁰` of them for `n = 20`. Its verdicts for `n ≥ 10` are therefore
withdrawn as evidence. Solver-based gates (MILP, CP-SAT) replace sampling from
here on.

## The gate in relation space, and the local criterion

**An exact, fast form of the circular gate.** Take as unknowns the values
`t_u = frac(φ(u)) ∈ [1/k, 1 − 1/k]`, one per direction. A vector `t` comes from
a character exactly when `Σ a_u t_u ∈ ℤ` for every integer relation
`Σ a_u u = 0`, and it suffices to impose this on a basis of the relation
lattice. `scripts/circrel.py` computes that basis by LLL (python-flint, on
`[I | W·D]`). On the `λ`-closure of `five_rho7` it has 289 relations, all with
coefficients in `{−1, 0, 1}` and at most 20 terms. The MILP then has small
integer ranges only. With `SOLVER=SCIP` it runs through OR-Tools' SCIP, an
independent branch and bound.

It maximises the least slack, so it returns `κ(U) = max_φ min_u ‖φ(u)‖` exactly,
the lonely-runner constant of the unit set:

| unit set | rank | directions | `κ` (SCIP, optimal) |
|---|---|---|---|
| E–I's `H` (unit edges) | 4 | 9 | 1/4 |
| its `λ`-closure | 4 | 27 | 1/4 |
| rotation words `ω, σ, λ, ρ₇` (`rot_1110`) | 4 | 81 | 1/4 (34 s) |
| rotation words, `σ^{±2}` (`rot_2110`) | 4 | 135 | 1/4 (74 s) |

**Why always 1/4: the Moser field is 4-colourable.** Circular colourings are
*adelic*. The feasible region `F(M)` is a finite union of polytopes with
rational vertices, so if it is nonempty it contains a character of finite
order `N`. Such a character is a sum of `p`-adic pieces, one for each prime
`p | N`. One place can already colour a whole field:

> **Local criterion.** Let `K` be a CM field, so that `z z̄ = 1` for its unit
> vectors, and let `v` be a place of the real subfield `K⁺` that does not split
> in `K`. The norm-one group `T(K⁺_v)` is then compact, so every unit vector of
> `K` is a `v`-adic unit. If some additive `φ(z) = frac_p(L(z))`, with `L` a
> `ℚ_p`-linear form on `K_v`, keeps `‖φ‖ ≥ 1/k` on all of `T(K⁺_v)`, then
> `⌊k·φ(z)⌋` properly `k`-colours the unit-distance graph on **all of `K`**.

**Theorem.** The unit-distance graph on the Moser field `ℚ(√−3, √−11)` has
chromatic number exactly 4.

The proof takes three steps.
- **The field sits in a 2-adic field where 2 does not split.** Since
  `33 ≡ 1 mod 8`, `√33` is a 2-adic integer. The field therefore embeds in
  `ℚ₂(ω)`, the unramified quadratic extension, and 2 does not split there.
- **The unit vectors fall into six classes.** Its norm-one units are, mod 4,
  exactly the six sixth roots of unity.
- **One character separates them.** `φ(α + βω) = frac₂((α + 2β)/4)` takes only
  the values 1/4, 1/2 and 3/4 on them.

The Moser spindle gives the lower bound.

`hn/adelic.py` and `scripts/moser2adic.py` check this exactly, at both places
above 2:
- 1 236 unit vectors, words in `σ`, `λ`, `ρ₇` and `ω`;
- all 1 004 unit edges of Exoo–Ismailescu's `H`, with none monochromatic;
- `tests/test_moser_field.py`.

**No 5-chromatic unit-distance graph lives in the Moser field**, whatever its
size. The project's 5-chromatic graphs needed `√247`, and de Grey's needed
`√−15`. That is now forced.

**The denominator principle, explained.** A unit vector with `p` in its
denominator can exist only where a place above `p` splits, because a
non-split place has a compact torus. So:

| field | effect |
|---|---|
| `ℚ(√−3)` | 3 ramifies and does not split: `x mod √−3` 3-colours it |
| Moser field | 2 does not split: the 2-adic 4-colouring |
| `+ √−15` (de Grey's `2e` rotation, denominator 8) | 2 now splits, and the 4-colouring dies |
| `+ λ` (Exoo–Ismailescu, denominator 25) | 5 splits: no field-wide coset colouring mod 5 |

**Which places could colour.** At an odd place with residue field `𝔽_p`,
unramified and non-split, the character reduces to `Tr(ȳu)/p` on the `p + 1`
norm-one residues. Deeper levels always smear a full coset of `(1/p)ℤ` across
the forbidden arc: the tangent lines `ū√d·𝔽_p` take `(p + 1)/2` distinct
values, so no single kernel contains them all. The traces met by the norm
class `n` are the `c` with `c² − 4n` a non-residue or 0. That leaves a finite
list:

| `k` | residue primes `p` with a local `k`-colouring |
|---|---|
| 4 | 3, 7 |
| 5 | 3, 5, 7, 19 |
| 6 | 3, 5, 7, 11, 17, 19 |

The primes up to `10⁵` were checked by computer. Beyond that the Weil bound
excludes the rest.

**The field of `five_rho7` passes the local test for six.** In
`K = ℚ(√−3, √−11, √−247)`:
- 2 splits (because of `τ = (119 + 3√−247)/128`), and so do 3, 5, 7, 13 and 19.
- The non-split places lie above 11 (residue field `𝔽₁₁`) and above the primes
  with `(−3/p) = (−11/p) = (−247/p) = −1` (29, …).
- None of these is 3, 5, 7 or 19.

So no single place 5-colours `K`, and the universe of the search is not
excluded by this test. The criterion is only sufficient, though. A finite
module can still be coloured by characters that combine several places, split
places among them, as the order-280 and order-20 colourings of `five_rho7` do.
Deciding that is the relation-space MILP's job, now running on the 594 units of
the `λ`-closure (HiGHS at `k = 5, 6`, SCIP at `k = 5`).

Related prior work: G. E. Moorhouse, *On the chromatic numbers of planes*
(draft, 2010), studies `χ(K²)` over fields by reducing to finite fields.

## The field of `five_rho7` is 5-colourable: reduction at 11

**The result.** Every unit-distance graph with vertices in
`K = ℚ(√−3, √−11, √−247)` is 5-colourable, however large. That is the field of
the 803-graph, of `five_rho7`, of the blocked module and of the `λ`-closure. So
**no search in this field could ever have found six**, and every growth run
there was bound to colour.

**Why.** Characters were the wrong family to look at. The right family is
*reduction at a place*.

The place above 11 does not split:
- `K⁺_v = ℚ₁₁(√33)`, which is ramified, with uniformiser `π = √33`;
- `K_v = K⁺_v(√−3)`, which is unramified over it, because −3 is a non-residue
  mod 11.

So every unit vector `u` of `K` is a `v`-adic unit of relative norm 1. It
reduces to the norm-one group `N₁` of `𝔽₁₂₁` (12 elements).

Every point `z ∈ K` has a residue `g(z) ∈ 𝔽₁₂₁`, taken relative to its coset of
`O_v`, and `g(z + u) = g(z) + ū`. So any colouring of the **finite plane**
`Cay(𝔽₁₂₁, N₁)`, 121 points of degree 12, colours the whole field. Its
chromatic number is **5** (SAT; 4 is UNSAT).

In coordinates: write `z = α + β√−3` with `α = a + bπ` and `β = c + dπ`. The
residue is `(units digit₁₁(a), units digit₁₁(c))`, where
`a = a₀ + a₂√741` and `c = b₀ + b₂√741/3`, with `√741 ∈ ℤ₁₁`.

`hn/adelic.py` (`reduce11`, `finite_plane_11_colouring`) and
`scripts/reduce11.py` check it exactly, at both places above 11:

| graph | points | edges | directions | monochromatic |
|---|---|---|---|---|
| `five_rho7` | 2 403 | 12 223 | 186 | 0 |
| 803-graph | 803 | 4 065 | 62 | 0 |
| `λ`-closure growth (`rho7_lamfull_kw1`) | 15 630 | 119 788 | 594 | 0 |
| blocked growth | 32 312 | 282 909 | 134 | 0 |
| `λK` growth | 15 930 | 122 336 | 392 | 0 |
| `ρ₇`/`H` growth | 15 942 | 134 255 | 186 | 0 |

In each case every unit vector reduces into `N₁`.

**What the old gates missed.** On a finitely generated module this colouring
is periodic through a finite 11-group. The periodic gates tried Eisenstein
ideals (`ℤ[ω]`, norm 13) and sampled cyclic quotients. The circular gate tried
arcs of the circle. None of them tried the residue field of the one prime that
does not split.

**The general rule.** Take any place `v` of `K⁺` that does not split in `K`:
- **Unramified, residue field `𝔽_q`:** `χ(K) ≤ χ(Cay(𝔽_{q²}, N₁))`, the
  unit-distance graph of the finite plane.
- **Ramified:** the norm-one residues are `±1`, so `χ(K) ≤ 3`. A field that
  holds a Moser spindle has no such place.
- **In a field containing `√−3`:** a non-split place has `(−3/q) = −1`, so
  `q ≡ 5 mod 6` or `q = 2`.

| `q` | 2 | 5 | 11 | 17 | 23 | 29 |
|---|---|---|---|---|---|---|
| `χ(Cay(𝔽_{q²}, N₁))` | 4 | 4 | **5** | … | … | … |

The row for `q = 3`, 7 and 13, which cannot occur next to `√−3`, gives 3, 4 and
(not needed). The last three columns are being computed.

**What a field for six must look like.** It must contain `√−3`, and every
place above 2, 5 and 11 must split, as must any other `q` whose finite plane is
5-colourable. It can have no ramified non-split place. The unramified
non-split primes of some candidates:

| field | ramified | unramified non-split `p < 400` |
|---|---|---|
| Moser `ℚ(√−3, √−11)` | 3, 11 (**11 does not split**) | **2**, 17, 29, 41, … |
| `ℚ(√−3, √−11, √−247)` | 3, 11, 13, 19 (**11 does not split**) | 29, 83, 107, … |
| `+ √−7` (de Grey's `4e` rotation) | 3, 7, 11, 13, 19 (all split) | 83, 173 |
| `+ √−7, √−15` | 3, 5, 7, 11, 13, 19 | none |

Adjoining `√−7` (or `√−2`) puts `√21` in the real subfield. That is a
non-residue unit at 11, so the place above 11 splits.

## Finite planes, the field screen, and a new universe: `ℚ(√−3, √−7, √−11)`

**Finite planes.** Take `q ≡ 5 mod 6`, the case that occurs next to `√−3`.
The finite plane is `G_q = Cay(𝔽_{q²}, N₁)`, where `N₁` is the norm-one circle
(`q + 1` points).

The graph has a clean structure:
- **Two unit steps and their difference.** Two unit steps whose difference is
  also a unit step differ by a sixth root of unity. So `G_q` is the union of
  `(q+1)/6` rotated triangular tori.
- **It is Ramanujan.** Its eigenvalues are Salié-type sums. We checked
  `|λ| ≤ 2√q` numerically for every `q < 400`.

Hoffman's ratio bound then gives `χ_f(G_q) > 5`, so **`χ(G_q) ≥ 6` for every
`q ≥ 53`**. For `q > 62` this follows from the Ramanujan bound alone; 53 and 59
were computed.

The same bound holds at every level `O/π^r`, because level-`j` eigenvalues are
`q^{r−j}` times level-`j` sums. The Delsarte LP gives nothing more.

| `q` | 2 | 5 | 11 | 17 | 23 | 29 | 41 | 47 | ≥ 53 |
|---|---|---|---|---|---|---|---|---|---|
| `χ(G_q)` | 4 | 4 | 5 | 6? | ≥ 7? | ≥ 6? | ≥ 6? | ? | ≥ 6 (Hoffman) |

How the uncertain entries were reached:
- **`q = 17`:** tabu search finds no 5-colouring in 2·10⁸ moves, and finds a
  6-colouring at once. The best independent sets found have 57 points, against
  `289/5 = 57.8`. SAT proofs are running.
- **`q = 23`:** tabu fails at 5 and at 6 colours.
- **`q = 29`, `q = 41`:** tabu fails at 5.

A marked entry is not yet a proof.

**The field screen.** `scripts/fieldscreen.py` lists the non-split places of a
multiquadratic CM field, using Kummer theory for its local Galois groups.

| field | non-split places, residue `𝔽_q` | verdict for six |
|---|---|---|
| Moser `ℚ(√−3, √−11)` | 2, 11, 17, 29, … | dead (2-adic: `χ = 4`) |
| `ℚ(√−3, √−7, √−15)` | 5, 41, … | dead (`χ ≤ 4`) |
| `ℚ(√−3, √−11, √−15)`, `ℚ(√−3, √−11, √−23)` | 11, … | dead (`χ ≤ 5`) |
| `ℚ(√−3, √−11, √−247)` (`five_rho7`) | 11, 29, … | dead (`χ = 5`) |
| **`ℚ(√−3, √−7, √−11)`** | **17, 41, 83, 101, …** | **open**, if `G₁₇` and `G₄₁` have `χ ≥ 6` |
| de Grey's `ℚ(√−3, √−7, √−11, √−15)` | 41, 101, 131, … | open, if `G₄₁` has `χ ≥ 6` |
| `ℚ(√−3, √−7, √2717)` | 59, 83, 89, … | open (Hoffman at every place) |
| `ℚ(√−3, √−7, √−11, √−247)` | 83, 173, … | open (Hoffman at every place) |

**A 5-chromatic graph in the new universe.** Take the carrier's forced pair at
`d² = 64/9`, with the composition rule of *Forced pairs compose*. It moves to
`d² = 16` with the rotation `cos φ = 1/8`, `sin φ = 3√7/8`, whose radical is
`√(16(256 − 144)) = 16√7`. De Grey's `4e` rotation `(31 + 3√−7)/32` then
spindles it.
- It is built by `TARGETS=16 BASE=3,7,11 scripts/tune.py`.
- Everything stays in `ℚ(√3, √7, √11)`, with complex coordinates in
  `ℚ(√−3, √−7, √−11)`, and needs no `√5` and no `√247`.
- `data/five_tuned_16_1_3_7_11.json` has **4 081 points and 27 242 edges**. It
  is not 4-colourable: CaDiCaL (284 s) and kissat independently.

**The first search there.**
- **Its `λ`-closure kills the cheap colourings.** Exoo–Ismailescu's rotation lies
  in `ℚ(√−11)`, so the closure stays inside the field. It has 378 unit vectors
  and rank 8. Every homomorphism to `ℤ/5`, `ℤ/7`, `ℤ/10`, `ℤ/12`, `ℤ/14` or
  `ℤ/15` that is nonzero on all units is gone. Sampling `ℤ/9`, `ℤ/11` and
  `ℤ/13` found none that is 5-colourable.
- **The circular gate is undecided.** SCIP finds no arc character in 30 minutes.
- **Growth is running.** It starts from the graph together with its `λ`-image,
  8 161 points (`data/F8_lam_kw1.json`).

**Two searches now run there.**
- **A plain search for a non-5-colourable graph.** The first `λ`-closure put
  5-denominators at only one of the two places above 5. At the other place
  every unit vector was integral, which left room for a 5-adic periodic
  colouring. Tabu search did not find one at level `5³` in 50 minutes, but
  the module is now closed under `λ̄` as well: 666 unit vectors, with both
  places above 5 non-integral. The run starts again from 12 241 points. The
  first run reached 27 614 points in the old module. There each hard step took
  kissat 8–30 minutes, and the translation agreement of its colourings was
  0.45–0.53, against 0.87 in the dead field.
- **A search for a distance-2 gadget.** Exoo and Ismailescu's theorem turns
  any unit-distance graph in which two points at distance 2 always get
  different colours into `χ ≥ 6`. The 2-edges of their `{1,2}`-graph lie in
  the Moser field, and so does every rotation needed to put a copy of the
  gadget on each of them, so the whole construction stays in
  `ℚ(√−3, √−7, √−11)`.

  The search imposes `c(A) = c(B)` for a pair at distance 2
  (`MODE=same grow_kw.py`). An UNSAT answer would be that gadget, and it would
  go through `verify6`-style checks before any claim.

Single-place residue gates on the 378-unit module show no local colouring:

| `p` | residues of the unit vectors | Cayley graph |
|---|---|---|
| 7 | 48, all of `𝔽₄₉*` | not 5-colourable |
| 11 | 54 | not 5-colourable |
| 13 | 84 | not 5-colourable |
| 19 | 120 | not 5-colourable |
| 23 | 132 | not 5-colourable |

These come from `scripts/ramgate.py`, which also handles ramified primes.

## Blind edges, the level-2 plane at 17, and fields with no local obstruction

**The growth scripts were half-blind.** `grow_kw.py` and its predecessors
looked for edges only along their own unit set `U`. The exact graph on the same
points can have more: unit-distance pairs along directions outside `U`, mostly
between rotated copies of the seed.
- In the `F8` checkpoint of 19 851 points (666 units) the exact graph has
  143 778 edges. The growth saw 136 954.
- The 6 824 unseen edges lie along 26 directions, and the saved colouring made
  **6 788 of them monochromatic**. The colourings were exploiting edges the
  growth could not see. This is where the high "translation agreement" came
  from.
- The exact graph is still 5-colourable: tabu repairs the colouring in 20 s.
  Kissat's model of the 21 627-point hard instance leaves 2 exact edges
  monochromatic, so that verdict needs a repair as well.

`scripts/grow_lean.py` now finds every unit-distance pair:
1. A KD-tree finds all pairs at float distance 1.
2. One pair per unknown direction is checked in exact arithmetic.
3. The direction joins `U` with its negative and conjugates, together with
   every edge along it.

On the `F8` λ-seed this recovers exactly the 6 811 missing edges, along 64
directions. The same script keeps its candidates in sorted numpy arrays: 0.66 GB
at 20 000 points, against 10.8 GB for the dict-based pool of `grow_kw.py` at
32 000 points.

**The level-2 plane at 17.** Every level gives an upper bound:
`χ(Γ(F8)) ≤ χ(Cay(O/17^r, T_r))` for each `r`. We tested whether level 2 could
be easier than level 1.
- **The graph.** Level 2 has 83 521 vertices of degree 306.
- **Tabu from the lift.** It starts from the best 5-colouring found for `G₁₇`
  (34 conflicts), which becomes 167 042 conflicts at level 2. In 2.4·10⁷
  moves it never improves on the lift.
- **No embedding of level 1.** A lift `σ(a) = τ(a) + q·s(a)`, with `τ` the
  Teichmüller lift, would embed `G_q` in level 2 and make the two levels
  equivalent. The conditions on `s` form a linear system over `𝔽_q`, and it
  is inconsistent for `q = 5, 11, 17` (rank 47 of 50, 239 of 242, 575 of 578).

So level 2 is not trivially equivalent to level 1. Still, no sign of a
5-colouring there either (`scratchpad` scripts `cay_tabu.c`, `lift_section.py`).

**Fields with no local obstruction at all.** Extending `F8` by one more
`√−d` removes the non-split places 17 and 41 for many `d`. With `d` squarefree
and below 400, `F8(√−d)` has no non-split place of norm below 53 (and none
ramified) for:

> 1, 2, 42, 43, 59, 66, 83, 86, 87, 103, 115, 118, 127, 154, 155, 166, 174,
> 185, 195, 203, 206, 213, 223, 230, 237, **247**, 251, 254, …

In these fields Proposition B leaves no local 5-colouring at any place or
level.

`F8(i)` needs no new coordinate field, because `i` is just the vector `(0, 1)`.
But `U ∪ iU` alone gives the Cartesian product `Γ(F8) □ Γ(F8)`, of chromatic
number 5. Only unit vectors outside `F8 ∪ iF8`, such as `(3+4i)/5`, mix the
two layers, and even they never close a triangle across them.

**`L16 = ℚ(√−3, √−7, √−11, √−247)` holds both families.** `five_tuned_16`
and `five_rho7` share their 402-point Moser-field carrier.
- **The union.** It has 6 080 points and 37 474 edges. CaDiCaL needs 107 s to
  5-colour it, far more than either graph alone.
- **Its units.** There are 918: the `F8` λ-closure, the 134 of the 247-module,
  and every edge direction of the seed.
- **Growth there.** Tabu first failed at 12 284 points, where kissat needed
  about 20 minutes (SAT). In `F8`, tabu first failed at about 22 000 points.

## Two-step distances, and the repulsive distance `2/√3`

**Where Exoo–Ismailescu's route stalls.** A unit-distance graph `H` with a
pair at distance `d` split by every 5-colouring, together with a finite
`{1, d}`-graph `W` that is not 5-colourable, gives `χ(ℝ²) ≥ 6`: put a copy of
`H` on every `d`-edge of `W`. `W` is known for four values of `d`:

| `d` | who |
|---|---|
| `(1+√5)/2` | Huddleston (Owings, Tetiva, Huddleston, Amer. Math. Monthly 115(2) (2008) 170–172); 31 vertices (Parts, [arXiv 2010.12656](https://arxiv.org/abs/2010.12656)) |
| `2` | Exoo–Ismailescu ([arXiv 1909.13177](https://arxiv.org/abs/1909.13177)) |
| `√3`, `(√3+1)/√2` | Polymath16, thread 14, comment 24460 (21 October 2019) |

**All four are two-step distances** `|u + v|`, with `u, v` unit vectors, at
turning angles 72°, 0°, 60° and 30°. Two points at such a distance share a
unit neighbour, so 5-colourings colour them alike more often than chance. The
gadget `H` asks for the opposite, and that is why it has never been found. In
the L16 seed (6 080 points, 10 random 5-colourings):

| `d²` | `d` | pairs | `P(same)` |
|---|---|---|---|
| **4/3** | **1.1547** | 17 138 | **0.079** |
| **16/3** | 2.3094 | 2 667 | **0.085** |
| **7** | 2.6458 | 4 398 | **0.090** |
| **28/3** | 3.0551 | 1 345 | **0.098** |
| 52/3, 19 | 4.16, 4.36 | 172, 146 | 0.121 |
| 9 | 3 | 1 490 | 0.141 |
| 19/3 | 2.5166 | 3 579 | 0.187 |
| 7/3 | 1.5275 | 21 580 | 0.241 |
| 3 | `√3` | 20 837 | 0.292 |
| 4 | 2 | 8 850 | 0.339 |

`2/√3` is the most repulsive distance. At `2/√3`, 5 202 pairs are split, with
both ends in one Kempe component, in 12 of 12 tabu colourings; at distance 2,
only 347 are. In L16, `2/√3` is **not** a two-step distance: `|1 + e^{iθ}|² = 4/3`
needs `cos θ = −1/3`, hence `√−2`, which L16 lacks. So these pairs have no common
neighbour.

**The witness side for `2/√3`.** None is known.
- The lattice `ℤ[ω]/√−3` with `{1, 2/√3}` forbidden is 5-colourable,
  periodically mod 6.
- The L16 seed's `{1, 2/√3}`-graph (54 612 edges) is 5-colourable (kissat,
  23 s).
- Minkowski sums in `ℚ(√−2, √−3)`, where the triangle `(1, 1, 2/√3)` exists,
  are 5-colourable up to 931 points.

**Several forbidden distances.** With more than one extra distance, the
lattice becomes a small witness:
- with `{1, 2/√3, √(19/3)}` forbidden, a 127-point patch is not 5-colourable;
- with `{1, 2/√3, √(7/3)}` forbidden, a 61-point patch is not 5-colourable.

A `W` with several distances needs one gadget per distance. So the search now
targets gadgets at the repulsive distances. It runs in four cloud workers,
following `notes/worker_jobs.md` and checked by `scripts/verify_pair.py`:
- two workers grow gadgets for eight `2/√3` pairs;
- one searches for a `{1, 2/√3}` witness;
- one maps the repulsion spectrum across the project's graphs.

**The witness side with several distances (24 September, evening).** Put the
repulsive distances together.
- **What the lattice alone gives.** `ℤ[ω]/√−3` forbids the distances
  `√(n/3)`. No single extra distance makes it 6-chromatic. With two or three
  extra distances it is often not 5-colourable (`scripts/lattice_witness.py`;
  16 such sets use only distances with `P(same) ≤ 0.141` in the L16 seed).
- **A verified witness.** `data/W_lattice_16_21_28_61.json` is a vertex-critical
  72-point lattice graph, with edges at `1, 4/√3, √7, √(28/3), √(61/3)`, that is
  not 5-colourable. CaDiCaL, Glucose, MiniSat and kissat agree, and drat-trim
  verifies kissat's DRAT proof.
- **What it would finish.** One unit-distance gadget per distance would give
  `χ(ℝ²) ≥ 6`, and the four distances are repulsive (0.085, 0.090, 0.098, 0.133).

**A cascade instead of four gadgets.** Once a unit-distance gadget forces
`2/√3` apart, every 5-colouring of the plane avoids `{1, 2/√3}`. A
`{1, 2/√3}`-graph can then act as the gadget for the next distance. It is far
denser, so forcing is easier. For example, the lattice with
`{1, 2/√3, √(7/3)}` forbidden is not 5-colourable on 61 points. So one
unit-distance gadget plus one two-distance gadget at `√(7/3)` would do.

**The L16 module has no cheap colourings.**
- **No local ones.** There are no non-split places below 53.
- **No circular ones, numerically.** Its units give 471 directions in rank 12.
  - The largest `min_u ‖φ(u)‖` found over characters `φ` is 0.024, against the
    0.2 a circular 5-colouring needs (4 000 restarts of coordinate ascent).
  - The same search finds 0.204 at once for the Moser module, which is
    4-colourable.
  - The exact MILP ran out of time, so this is evidence, not proof.

## An open question closed: the plane over `ℚ(√3, √11)` is 4-chromatic (25 September)

This is a by-product of the arithmetic built for six, and not a step towards
six. It settles a question that was open in print.

**Theorem.** `χ(ℚ(√3, √11)²) = 4`. So no 5-chromatic unit-distance graph has
all its coordinates in `ℚ(√3, √11)`.

**The question, as it stood.**
- `ℚ(√3, √11)` is the smallest field whose plane contains a Moser spindle
  (Moorhouse 2010, Prop. 1.4). So `χ ≥ 4`, and Moorhouse wrote: "We have not
  determined the exact value of `χ(K²)` in this case."
- Madore ([arXiv 1509.07023](https://arxiv.org/abs/1509.07023), Prop. 4.6)
  proved `4 ≤ χ ≤ 5` by reducing at a place over 11.
- Exoo–Ismailescu ([arXiv 1805.00157](https://arxiv.org/abs/1805.00157), DCG
  2020): "One interesting question is whether there exists a 5-chromatic unit
  distance graph which can be embedded in `ℚ[√3, √11] × ℚ[√3, √11]`."
- Polymath16, [thread 3](https://dustingmixon.wordpress.com/2018/05/01/polymath16-third-thread-is-6-chromatic-within-reach/):
  "it would be nice to decide if the chromatic number of this subfield is 5."
- Voronov, in Polymath16 [thread 17](https://dustingmixon.wordpress.com/2021/02/01/polymath16-seventeenth-thread-declaring-victory/)
  (July 2021): "it seems likely that `χ(Q(i, √3, √11)) = 4` ... But as far as
  I know, nobody has proved this yet."

**The proof.** Identify the plane with `K = ℚ(i, √3, √11)`. A unit vector is
then a `u ∈ K` with `u ū = 1`.
1. **The completion over 2.** `√33` is 2-adic, since `33 ≡ 1 (mod 8)`. So
   `ℚ(√3, √11)` has two places over 2, each with completion `ℚ₂(√3)`.
2. **The place is inert.** Neither `−1` nor `−3` is a square in `ℚ₂`, so `i`
   is not in `ℚ₂(√3)`. Adjoining it gives `ℚ₂(√3)(√−3)`, which is unramified.
3. **Unit vectors reduce to nonzero residues.** The local ring is
   `ℤ₂[√3][ω]`, with residue field `𝔽₄`. Every unit vector is a unit of it,
   with a nonzero residue.
4. **The colouring.** Colour `z` by the residue of `z` minus its 2-adic
   fractional part. A unit step adds a nonzero element of `𝔽₄`, so the
   colouring is proper, with four colours.

This is `hn.adelic.q311_colour`.

**Checks.** `tests/test_q311.py` verifies:
- 810 unit vectors, including `(3 + 4i)/5` and `(√33 + 4i)/7`, all reduce to
  nonzero residues at both places;
- the colouring is proper on random unit steps, on the Moser spindle, and on
  Exoo–Ismailescu's 214-point graph;
- on 3 012 further edges (`data/ei_rho7.json`) it has no monochromatic edge.

**Why Moorhouse and Madore stopped short.** They reduce the coordinates
`(x, y)`, which needs `x² + y²` to be anisotropic modulo `𝔪` or `𝔪²`.
- Over 2 with `√3` present that fails, since `1 + 1 ≡ 0 (mod 𝔪²)`.
- A unit vector like `(−1/2, √3/2)` has non-integral coordinates, yet it is
  integral in `ℤ₂[√3][ω]`.

Reducing `z = x + iy` instead — the Hermitian form, `notes/local_colourings.md`
§2 — sees the `ω` that the coordinates hide.

**Who came closest.** The 2-adic idea is not ours.
- In thread 2 (25 April 2018, comment 4013) David Speyer 4-coloured the *Moser ring*, the
  elements of `ℚ(√−3, √−11)` integral over `ℤ[1/3]`. He used exactly this
  reduction, with colours in `ℤ[ω]/2 = 𝔽₄`. In thread 3 (comment 4206) he gave
  8-periodic variants.
- Gibbs and Hubai found that all such colourings have period 8.
- Dúcz ([arXiv 2606.12325](https://arxiv.org/abs/2606.12325)) 4-coloured the
  Moser lattice and ring in 2026.

What is ours is the step from the ring to the whole plane. The place over 2
is inert in `ℚ(i, √3, √11)`, so every unit vector of the plane is a 2-adic
unit, not only those of the ring. Denominators of 2 are handled by cosets.

**A paradox from Polymath16, explained.**
- In [thread 13](https://dustingmixon.wordpress.com/2019/07/08/polymath16-thirteenth-thread-bumping-the-deadline/)
  Parts chained Exoo–Ismailescu's forced alike pairs at distance 8/3 into
  alike pairs at every distance `8/9ⁿ`, whose sum is 1. He offered this as a
  "funny proof" that this field needs five colours, and asked why the colour
  is lost in the limit.
- In the colouring above, every pair at distance `8/9ⁿ` is indeed alike,
  since `(8/9ⁿ)u` is divisible by 8 in `ℤ₂[√3][ω]`. The colouring is still
  proper.
- It is continuous for the 2-adic topology, not for the real one, which is
  where the limit was taken.

**By-products** (`notes/local_colourings.md` §8):
- `χ(ℚ(√d)²) ≤ 4` for `d ≡ 3 (mod 8)`. This extends Moorhouse's Theorem 8.1,
  which excluded `d ≡ 47, 59, 83 (mod 84)`, to `d ≡ 59, 83, 131 (mod 168)`.
- A real field `F` with `χ(F²) ≥ 5` needs `−1` to be a square in its
  completions over 2 (for small residue fields). It also needs no place with
  residue field `𝔽₃` or `𝔽₇`.

We found no proof of this theorem in any paper, Polymath16 thread or web
search; the closest is Speyer's colouring of the Moser ring. It has not been
refereed.

## Where this work stands in the literature

`notes/literature.md` compares the project with the published record, with
links. In short:
- **The route to six is known.** It is Exoo–Ismailescu's: a two-distance
  witness plus a unit-distance gadget, which Polymath16 calls "virtual edges".
- **Known witnesses.** Witnesses exist for `φ`, `2`, `√3` and
  `(√6 + √2)/2`. Colouring-guided growth at four colours is Heule's and
  Parts'.
- **Known reduction.** Reduction of field planes modulo a prime is Moorhouse's
  and Madore's.
- **Known 2-adic colourings.** Speyer 4-coloured the Moser ring by the
  Hermitian reduction over 2 (Polymath16, thread 2, comment 4013).
- **Not found anywhere else:**
  - the theorem above, which carries that reduction to the whole plane;
  - the CM whole-field results, with their thresholds for six;
  - the repulsion spectra, and the two-step explanation of why every known
    witness distance is attractive;
  - `2/√3` as the gadget distance;
  - the 72-point multi-distance witness;
  - skeleton and `MODE` growth.

## Galois conjugation carries gadgets: a witness that needs one gadget (25 September)

**The observation.** Let `K` be a CM field, as all of ours are, and `σ` any
automorphism of `K`.
- **A graph automorphism.** Complex conjugation commutes with `σ`. So if
  `u ū = 1` then `σ(u) · conj σ(u) = σ(u ū) = 1`: `σ` maps unit vectors to unit
  vectors. It is therefore an automorphism of the unit-distance graph `Γ(K)`,
  although it moves points wildly in the real plane.
- **It carries gadgets.** Let `H ⊂ K` be a unit-distance graph in which a pair
  at squared distance `d²` is split in every 5-colouring. Then `σ(H)` does the
  same for `σ(d²)`, which is again positive.

**What it changes.** In the Exoo–Ismailescu route a witness `W` needs one gadget
per non-unit distance. With Galois it needs one per Galois orbit of distances.
We found nothing like this in the literature or in Polymath16.

**A verified witness of the new kind.** `data/W_moser_orbit_9_33.json`:
- **Size.** 187 points in `ℚ(√−3, √−11)`, vertex-critical.
- **Edges.** 508 at distance 1, and 495 at the orbit `d² = (9 ∓ √33)/6`
  (`d = 0.7366` and `1.5676`).
- **Verdict.** Not 5-colourable. CaDiCaL, Glucose, MiniSat and kissat agree,
  and drat-trim verifies the proof.
- **Cost.** It needs one gadget, at 0.7366 or equivalently at 1.5676.

**Repulsion is Galois-invariant, as it must be.** Across 16–24 tabu colourings
of the L16 seed, conjugate distances have almost the same `P(same)`:

| orbit | `P(same)` |
|---|---|
| `(9 ∓ √33)/6` | 0.205 / 0.212 |
| `(14 ∓ 2√33)/3` | 0.079 / 0.086 |
| `(7 ∓ √33)/2` | 0.133 / 0.132 |
| `(31/6 ∓ 5√33/18)` | 0.135 / 0.139 |

So an orbit is repulsive or attractive as a whole.

**The tension that remains.**
- **The witness side.** A witness needs distances that constrain colourings,
  that is, attractive ones. The only orbit that makes a 865-point Moser ball
  refuse five colours is the two-step orbit `(9 ∓ √33)/6`.
- **The gadget side.** A gadget is easiest at a repulsive distance.

**Four cloud searches follow from this.**
- **`orbitw`.** Does the 18 524-point L16 growth graph (`data/L16_kw2.json`)
  refuse five colours once the edges of the repulsive orbit `(14 ∓ 2√33)/3`
  (`d = 0.9149`, `2.9149`) are added?
  - tabu fails with 366 conflicts, against 108 without them;
  - kissat is running for 12 hours.
- **`w0915`.** Grow a witness directly as a `{1, 0.9149, 2.9149}`-graph.
  `scripts/grow_lean.py` now accepts exact extra distances, via the JSON keys
  `dist2_exact` and `units2`.
- **`g0915`.** Grow a unit-distance gadget at 0.9149 or 2.9149, on four
  target pairs.
- **`g0737`.** Grow a unit-distance gadget at 0.7366 or 1.5676, which would
  complete the verified 187-point witness.


## Voronov's second case: the plane over `ℚ(√2, √3)` is 4-chromatic (25 September)

In Polymath16 thread 17, Voronov named two cases: `χ(ℚ(i, √3, √11)) = 4` and
"case (2, 3)". The 2-adic argument settles the second as well.

**Upper bound.** `ℚ(√2, √3)` has a single place over 2.
- It is totally ramified, with residue field `𝔽₂`.
- `i` is not in the completion, so the place does not split in `ℚ(i, √2, √3)`.
- The extension contains `√−3`, so it is unramified, with residue field `𝔽₄`.

So every unit vector reduces to a nonzero element of `𝔽₄`.

**Lower bound.** A chain of three unit rhombi along `(1, 0)`, `(0, 1)` and
`(−2/3 − √2/6, −2/3 + √2/6)`. Their sum has squared length exactly 1/3, so the
chain closes at distance 1. The graph has 10 vertices and 16 edges.
- Three solvers find no 3-colouring.
- drat-trim verifies kissat's proof.

See `notes/local_colourings.md` §10, `tests/test_q23.py` and
`certificates/chain23_no3coloring.json`.


## Correction: `χ(ℚ(√3, √11)²) = 4` is Fischer's theorem (1994) (25 September)

A literature search for the quadratic field `ℚ(√47)` turned up two papers of
K. G. Fischer that none of Moorhouse, Madore, Exoo–Ismailescu or Polymath16
cites:
- *A planar geometric graph of chromatic number four*, Congr. Numer. 104
  (1994) 73–79 (Zbl 0836.05030). It proves that `ℚ(√p, √q)²` has an additive
  4-colouring, into `ℤ/4`, for squarefree coprime `p ≡ 3`, `q ≡ 11 (mod 16)` with
  `pq ≡ 1 (mod 32)`, and concludes `χ(ℚ(√3, √11)²) = 4`.
- *Additive K-colorable extensions of the rational plane*, Discrete Math. 82
  (1990) 181–195. As summarised by Payne (arXiv 0707.1177), it proves
  `χ(ℚ(√N)²) ≤ 4` for `N ≡ 3 (mod 8)`.

So the entry "An open question closed" above claims too much: the question was
open in the later literature, but Fischer had answered it. What remains ours,
as far as we know, is `χ(ℚ(√2, √3)²) = 4` (Fischer's hypotheses exclude it) and
the short criterion behind both proofs. We have read only the zbMATH summaries
of Fischer's papers. The note, the READMEs and `notes/literature.md` now credit
Fischer, and the two mathematicians who received the first version of the note
are being told.

## The plane over `ℚ(√47)`: first experiments (25 September)

Moorhouse's classes `d ≡ 47, 143, 167 (mod 168)` are the real quadratic fields
where no bound below 5 is known; the smallest is `ℚ(√47)`, with
`3 ≤ χ ≤ 5` (Fischer 1990 or Moorhouse Thm 8.6 below, reduction at 11 above).
At 2 the place splits in `ℚ(i, √47)`, since `ℚ₂(√47) = ℚ₂(i)`, so no 2-adic
colouring exists.
- **Odd cycles.** Unit vectors of height at most 244 give an odd cycle of
  length 13 (CP-SAT; lower bound 11). With only the axes and the
  `ℚ(√−47)` vectors `(±23 ± i√47)/24`, the shortest odd cycle is longer than 37.
- **Balls are 3-colourable.** With the 48 unit vectors of height at most 40,
  the ball of radius 5 in the Cayley graph (2 248 121 points, 10 439 472 edges)
  is 3-colourable; with the 28 vectors of heights 1, 5 and 40, so is the ball of
  radius 6 (751 073 points).
- **No periodic 3-colouring.** For the 48-vector module `M ≅ ℤ⁴`, no coset
  3-colouring exists, and `Cay(M/pM, U)` is not 3-colourable for
  `p = 8, 9, 11, 16, 17, 18, 19, 22, 23, 24, 25, 27`; for the other `p ≤ 27`
  some unit vector lies in `pM`. So a 3-colouring of the module, if one exists,
  has no period lattice of exponent at most 27.
- **Cores wrap around.** The smallest non-3-colourable core of `Cay(M/8M, U)`
  has 7 vertices, but 4 of its 12 edges do not lift to `M`.

The prototype scripts for these experiments are not yet in the repository.
Whether `χ(ℚ(√47)²)` is 3 or 4 (or 5) remains open.

## Source check of the note (25 September)

Before the correction was sent, every statement in the note about other work
was checked against the source itself: the zbMATH entries for Fischer (1990,
1994) and Johnson (1987); the papers of Payne, Moorhouse, Madore,
Exoo–Ismailescu, Heule, Dúcz and Voronov–Neopryatnaya–Dergachev; and the
Polymath16 comments of Speyer, Gibbs and Voronov. The prime decompositions
were recomputed with PARI/GP, and the tests of both theorems pass. Changes:
- Fischer (1994) *proves the existence* of an additive 4-colouring; the note
  said "constructed".
- Madore's ¶6.6 already states his Prop. 3.2 for any quadratic form, so
  Theorem 2 is a case of it. The note now says so, and describes its own
  contribution as the choice of coordinates.
- Speyer coloured the Moser ring by projecting `R/2R ≅ 𝔽₄ × 𝔽₄`; the
  coordinates `α + βω` are ours. Gibbs reported Hubai's "analysis and computer
  search". Voronov is now quoted word for word.
- Two related works are now cited: Fischer on the connected components of
  `ℚ(√N₁, …, √N_d)²` (Congr. Numer. 72, 1990) and Johnson's status report
  (Geombinatorics 9, 2000). We have not seen the report, nor the full texts
  of Fischer's papers; the abstract of Fischer (1990) is not available online.

## Fischer (1990) read in full (25 September)

The full text of *Additive K-colorable extensions of the rational plane*
(Discrete Math. 82 (1990) 181–195), which is in Elsevier's open archive, was
read. It treats `ℚᵈ` and the quadratic fields `ℚ(√N)`; it says nothing about
`ℚ(√2, √3)` or other biquadratic fields.
- **Thm 1.** The components of `Fᵈ` are the translates of the group `C₀`
  generated by the unit vectors, so it suffices to colour `C₀`. This is the
  coset step, before Moorhouse and Madore. Note v4 credits it.
- **Thm 8.** `ℚ(√N)²` is 2-colourable exactly when `N ≢ 3 (mod 4)`. Johnson
  proved the "if" part independently.
- **Thms 9, 10(i).** An additive 3-colouring for `N ≢ 2 (mod 3)`, and an
  additive 4-colouring for `N ≡ 3 (mod 8)`: a linear functional into `ℤ₍₂₎`
  followed by reduction modulo 4, so already a reduction at 2. Note v4 says so.
- **Thm 10(ii).** For `N ≡ −1 (mod 24)` there is no additive `k`-colouring
  with `k ≤ 6`: with `a = (N + 1)/2`, `b = (N − 1)/2`, the unit vector
  `(b + i√N)/a` gives `1/2, 1/3 ∈ C₀`. This covers `N = 47`, so any
  3-colouring of `ℚ(√47)²` is non-additive, which fits the experiments above.
  For `N = 167` (Example 4) there is none with `k < 11`.

## Level 2 at 11; two square roots; the plane over `ℚ(√3, √5)` (25 September)

- **Level 2 at 11.** Reduction modulo 11 gives `χ(ℚ(√47)²) ≤ χ(G₁₁) = 5`,
  because 11 splits in `ℚ(√47)`. Reduction modulo 121 gives the bound
  `χ(Cay((ℤ/121)², U₂))`, where `U₂` is the 132 unit vectors modulo 121. That
  graph (14 641 vertices, 966 306 edges) has no proper 4-colouring: kissat,
  CaDiCaL and Glucose all return UNSAT with a unit triangle pinned. Level 1
  checks as 5- but not 4-colourable. So the second level gives nothing below 5.
- **Voronov's question** (Polymath16, thread 17, comment 29283): can a field
  generated by two square roots of primes carry a 5-chromatic graph? For
  `ℚ(√3, √q)` the answer is no unless `q ≡ 5, 23 (mod 24)`: reduction at 3
  gives `χ = 3` when `q ≡ 1 (mod 3)`, and Theorem 2 gives `χ ≤ 4` when `q = 2`
  or `q ≡ 1, 3 (mod 8)` (`notes/local_colourings.md` §11).
- **`ℚ(√3, √5)`, the smallest open case.** `τ = (2 + i√5)/3` makes `1/3` a sum
  of unit vectors, and a chain of six unit rhombi (`data/chain35.json`,
  19 vertices) has no proper 3-colouring. Reduction at 11 gives `χ ≤ 5`. So
  `4 ≤ χ(ℚ(√3, √5)²) ≤ 5`.
- **False evidence first.** Before the chain, Minkowski balls and growths at
  three and four colours up to 83 000 points were all 3-colourable. They stayed
  near the origin; the chain reaches radius about 3.5.
- A four-colour growth from the twelve turns of the chain about the origin is
  running.

## The planes over `ℚ(√3, √q)` (25 September)

The lemma behind the `ℚ(√3, √5)` chain works for every squarefree `q ≡ 2 (mod 3)`.
There 3 splits in `ℚ(√−q) ⊂ ℚ(√3, √q)(i)`. A generator `α` of the `h`-th
power of a prime above 3 has norm `3^h`, and `Tr(α²)` is prime to 3, so
`α/ᾱ + ᾱ/α` has exact denominator `3^h`. Hence `1/3` is a sum of unit vectors,
and the rhombus chain shows `χ ≥ 4`. With reduction at 3 and Theorem 2:
- `χ(ℚ(√3, √q)²) = 3` for `q ≡ 1 (mod 3)`;
- `= 4` for `q` even or `q ≡ 1, 3 (mod 8)`: for primes, `q = 2` or
  `q ≡ 11, 17 (mod 24)`;
- `≥ 4` for `q ≡ 5, 23 (mod 24)`, the only open class.

`tests/test_q3q.py` checks the generators for `q ≤ 113`, and for `q = 17` a
chain of 90 rhombi built from `(8 + i√17)/9`, which has no proper 3-colouring.
For `q = 17` the value 4 is new as far as we know; Fischer's family covers
`q ≡ 11 (mod 32)`, and states the lower bound only for `q = 11`.

The search for a 5-chromatic graph over `ℚ(√3, √5)` goes on. The growths at
four colours stay easy. Their colourings are not periodic at the places over
7, 13 or 17, and no degree-1 place up to 61 four-colours the module of the
chain seed.

## More square roots (25 September)

The dichotomy of Theorem 5 (of `notes/local_colourings.md` §11) holds for every multiquadratic `L ∋ √3`: `χ(L²) = 3`
when every other generator, with any factor 3 removed, is `≡ 1 (mod 3)`, and
`χ(L²) ≥ 4` as soon as one is `≡ 2 (mod 3)` (the subfield `ℚ(√−q)` of `L(i)`
supplies `1/3`). PARI/GP gives residue degree 1 above 3 for `ℚ(√3, √7)`,
`ℚ(√3, √7, √13)` and `ℚ(√3, √7, √13, √19)`, and 2 for six fields with a
generator `≡ 2 (mod 3)`. `notes/local_colourings.md` §11.

## The prime 2 was the wall (25 September)

The growths over `ℚ(√3, √5)` stayed 4-colourable up to 112 000 points, and the
module gate found no periodic colouring at the odd primes it checked. The gate
never looks at 2, and 2 is the answer. It splits in `ℚ(i, √3, √5)` with residue field `𝔽₄`.
The unit vectors `ζ^a τ^b` are all units there. Reduction `z ↦ z mod w₂ ∈ 𝔽₄`
sends a unit step `u` to `ρ(u) ≠ 0`, so it is a proper 4-colouring of every
graph those units can build. The two runs targeting pairs at `d² = 7/3` and
`d = 2` were stopped: they could not succeed.

In general (`notes/local_colourings.md` §12, Proposition C), a split place with
residue field `𝔽_q` colours the graph of the edges that are units there with
`χ(H_q)` colours. Here `χ(H₄) = 4` and `χ(H₉) = 3` (`tests/test_split_places.py`).
So over `ℚ(√3, √5)` a 4-chromatic graph needs an edge vector that is not a unit
above 3, and a 5-chromatic one also needs one that is not a unit above 2.
The same holds in de Grey's, Voronov–Neopryatnaya–Dergachev's and
Exoo–Ismailescu's fields, where 2 splits with residue field `𝔽₄`. That is why
their spindle rotations carry a power of 2 in the denominator.

Other findings of the day:
- `1/√3` is a sum of four unit vectors of `ℚ(i, √3, √5)`, which gives a
  13-vertex chain of four rhombi with no proper 3-colouring
  (`tests/test_q35.py`). Three would mean a point on a genus-1 curve; none has
  small height.
- A split-place gate with deep units (`scripts/experiments/split_gate_q35.py`)
  scales by a power of the uniformiser and reduces at `w^A w̄^B`. Results:
  - `ζ, τ, (1 + i√15)/4`: 4-colourable at 2 at the second level.
  - `ζ, o₁, (1 + i√15)/4`: no 4-colouring at 2 up to 1 048 576 points (kissat).
    Here `o₁` has odd valuation above 2.
  - With `τ` added (252 units), none at 3 (59 049 points) or at 5 (up to
    390 625 points) either.
- The Voronov–Neopryatnaya–Dergachev construction `M₃ ∪ ψM₃` does not transfer
  directly. From `ζ, τ` the set `M₃` is 3-colourable. With
  `(1 + i√15)/4` added, `M₂` (5 833 points) is 4-chromatic, containing a
  19-vertex 4-chromatic subgraph of radius 2. But `M₂ ∪ (7 + i√15)/8 · M₂` is
  still 4-colourable.

A colouring-guided growth at four colours inside the 252-unit module is running.
Unlike every earlier run, its colourings are tight: about a thousand rainbow
candidates at each step, and tabu gives way to kissat from 13 000 points on.

## Two square roots without `√3` (25 September)

Proposition A, run over every pair of primes `a < b < 60`, settles most of
Voronov's second question locally (`notes/local_colourings.md` §13). The input
is the non-split places of `K = ℚ(i, √a, √b)` below 200.
- **A ramified place above 2** makes the plane bipartite. The residues `±1`
  coincide in characteristic 2.
- **An unramified place with residue field `𝔽_q`** gives `χ(G_q)`.

Of the 120 fields without `√3`:
- 28 are bipartite, 14 are at most 3-chromatic and 33 at most 4-chromatic;
- 28 are bounded by 5, through `G₁₁` or through `G₁₉`;
- 17 have no non-split place with `q ≤ 19`.

New finite-plane values:
- **`χ(G₁₉) = 5`.** The plane has no triangle and a linear 5-colouring. So
  `ℚ(√5, √7)`, bounded only above 19, is locally consistent with a
  triangle-free 5-chromatic graph.
- **`χ(G₄) = 4`.**

With `√3`, the table reproduces Theorem 5 (§11). The one exception is `ℚ(√3, √29)`,
whose first non-split place is above 23.

Also recorded today:
- The four-rhombus units are square roots of `τ` up to roots of unity:
  `c₁ c₂ = −τ`, `c₂ = ζ⁹ c₁`, and `c₃ = conj(ζτ)`. They have odd valuation
  above 3, as `τ` has even valuation there.
- A pool of 2 954 small unit vectors was sorted by depth above 2 and 3.
  - The 15 204 units of depth at most 1 above 2 have no periodic 4-colouring at
    the levels `(2, 2)`, `(3, 3)` or `(4, 4)` above 2. At `(3, 3)` they meet
    every residue class. The 36 units `ζ^a o₁^{±1}` alone are 4-colourable at
    `(2, 2)`, so richness matters.
  - The 15 300 units of depth at most 2 above 2 and at most 1 above 3 have no
    periodic 4-colouring at 2 up to `(4, 4)`, at 3 at `(2, 2)`, or at 5 up to
    `(2, 1)`.
- The Voronov–Neopryatnaya–Dergachev shape `M₃ ∪ (7 + i√15)/8 · M₃`, built
  from `ζ`, `c₁` and `τ`, has 42 913 points and 588 new edges. It is still
  4-colourable, but CaDiCaL needs 172 s to find the colouring.
- The four-colour growth in the 252-unit module reached 13 708 points. From
  then on each step needs kissat for up to half an hour.

## Finite planes: Moorhouse's table continued (25 September)

For `q ≡ 1 (mod 4)` the substitution `(a, b) = (x + iy, x − iy)` makes the
hyperbola graph `H_q` of Proposition C the unit-distance graph of `𝔽_q²`, the
graph of Moorhouse's Table 6.1 (`notes/local_colourings.md` §12). This gives:
- **`χ(𝔽₁₃²) = 5`**, settling Moorhouse's "5 or 6". The value `χ(H₁₃) = 5` was
  already certified.
- **`χ(𝔽₁₇²) ≤ 6`**, from Moorhouse's "5, 6 or 7". The colouring is
  `(x, y) ↦ ⌊((3x + 6y) mod 17)/3⌋`: the line `αx + βy = r` meets the unit
  circle exactly when `α² + β² − r²` is a square, and `45 − r²` is not a
  square for `r = 0, 1, 2`.

The same *interval colourings*, with `m` consecutive parallel lines per colour,
extend Vinh's pairs of lines. They are optimal for `q = 7, 13, 19`, and give
the upper bounds of the continued table.

| `q` | 19 | 23 | 29 | 31 | 37 | 41 | 43 |
|---|---|---|---|---|---|---|---|
| `χ(𝔽_q²)` | 5 | 5–8 | 5–6 | 5–8 | 5–8 | 5–7 | 5–8 |

The lower bounds come from SAT: no 4-colouring for `q = 23, 29, 31, 37, 41, 43`.

**Five colours for `𝔽₁₇²`.** Still open. What was tried:
- **Local search.** Tabu search and a hybrid evolutionary search stop at exactly
  two monochromatic edges, and never reach one in 5·10⁷ moves. In all 28 such
  colourings the two edges touch a common isotropic line `x ± 4y = c`, which
  two random edges do with probability about 0.4.
- **Plain CDCL.** kissat, kissat on a satsuma lex-leader version and CP-SAT
  ran for 25 to 50 minutes each without an answer; kissat on the hard cube
  below is still running.
- **Cube and conquer.** With one edge pinned and value precedence on the other
  colours, `march_cu` returns 8614 cubes, and `drat-trim` checks that they cover
  every case. They are almost all degenerate cases, where a colour first
  appears late, and the first 7000 fall within 13 seconds each. The last cube
  only asks that colour 2 appear among the first 23 vertices, and it is as hard
  as the whole problem.
  Cubing the plain CNF on colour variables alone gives cubes of depth 12 or 16
  that each take minutes.
- **Symmetric colourings.** No 5-colouring satisfies `c(gx) = π(c(x))` for a
  rotation `g` of order 4, 8 or 16 about a point and any colour permutation `π`
  whose order divides that of `g` (SAT). For the half-turn only `π = 1` was
  checked, and reflections were not checked.

**The plane over `ℚ(√5, √7)`.** It contains a unit 5-cycle,
`1 + s̄ − t + s − t̄ = 0` with `t = (2 + i√5)/3` and `s = (1 + i√35)/6`, so
`3 ≤ χ ≤ 5`. The Minkowski ball `U + U + U` of radius 1.5 for the 130 unit
vectors of height at most 60 (187 003 points) is 3-colourable. A three-colour
growth from `U + U` (8 581 points) found candidate points seeing all three
colours only in its first 19 steps; after that none, up to 50 000 points. So a
4-chromatic graph over this field, if there is one, is not found by local
growth from these units.

**Also.** `H_q` is the hyperbola graph `HG(𝔽_q)` of Bardestani and
Mallahi-Karai (arXiv 1507.05300), which appears inside the graph of every
isotropic quadratic form.

## Finite planes: six colours from the three-point bound (25 September)

The lower bounds of Moorhouse's table (continued in
`notes/local_colourings.md` §12) stopped at 5 because SAT cannot see the
obstruction. Local search suggests that `α(𝔽_q²)` is far below `q²/5` (it finds
`0.13–0.17 q²` for `23 ≤ q ≤ 43`), but a small `α` is a counting fact that
CDCL does not find. kissat ran 40 minutes on `𝔽₂₉²` with five colours, and 30 on `𝔽₂₃²`
with six, without an answer. Both kinds of plane are vertex-transitive, so
`χ ≥ q²/α`, and it is enough to bound `α` (`notes/local_colourings.md` §14).

**What did not work.**
- **Hoffman and Delsarte.** The ratio bound is `0.21–0.25 q²` for
  `23 ≤ q ≤ 53`; the Delsarte linear programme on the circles gives the same
  numbers.
- **Local configurations.** Conditional constraints from unit triangles,
  Moser spindles and rigid templates, over all placements, lower the linear
  programme by at most 2%.
- **Local ratios.** A subgraph needs about half the plane before its
  independence ratio falls below 1/5.
- **CP-SAT on `α`.** Its bound for `𝔽₂₃²` stayed at 163 after 10 minutes.

**The three-point bound.** Schrijver's semidefinite bound for codes, moved to
the plane: the pair frequencies `g` and triangle frequencies `z` of a
recentred, randomly turned independent set satisfy two positive semidefinite
conditions (`M₁ = [z(a, b)]`, `M₀ = [g(b − a) − z(a, b)]`) and linear ones. The
rotation group splits both matrices into real blocks of size about `q`
(`scripts/threepoint.py`).
- **Close for small `q`.** `𝔽₇²`: 14.09 (`α = 14`); `𝔽₁₁²`: 29.18 (28);
  `𝔽₁₃²`: 42.32 (39 found).
- **Solvers.** Clarabel needs about 2 GB per thousand triangle classes and was
  killed at `q = 37`; cvxopt's interior point takes five minutes an iteration
  there; SCS stalls. DSDP solves the primal of `q = 37` in six minutes, but its
  dual is poor: at `q = 23` a certificate built from DSDP's dual gave 726, and
  276 after an LP polish, where the optimum is 108.55. The dual is therefore
  recomputed on the null spaces of the blocks at DSDP's optimum, a small
  semidefinite programme. `scripts/threepoint_verify.py` checks it in interval
  arithmetic, with an exact rational `LDLᵀ` for each dual matrix.

**Results, certified** (`data/threepoint/`):

| plane | `n` | `α ≤` | `n/5` |
|---|---|---|---|
| `G₂₉` | 841 | 163.25 | 168.2 |
| `𝔽₃₇²` | 1 369 | 259.90 | 273.8 |
| `G₃₇` | 1 369 | 263.64 | 273.8 |
| `𝔽₄₁²` | 1 681 | 327.68 | 336.2 |
| `G₄₁` | 1 681 | 300.73 | 336.2 |
| `𝔽₄₃² = G₄₃` | 1 849 | 347.79 | 369.8 |
| `𝔽₄₇² = G₄₇` | 2 209 | 371.42 | 441.8 |

So `χ ≥ 6` for all seven. With the colourings of `notes/local_colourings.md`
§12, `χ(𝔽₄₁²) ∈ {6, 7}`. With Proposition B, `χ(G_q) ≥ 6` for every prime
`q ≥ 29` except 31. The same programme gives `α(G₁₃) ≤ 42.64`, so
`χ(G₁₃) ≥ 5` (`data/threepoint/inert13.npz`).

> **Corrected later** (pre-release audit, 26 September). The step needs
> integrality: `169/42.64 < 4`, but `α` is an integer, so `α(G₁₃) ≤ 42` and
> `χ(G₁₃) ≥ 169/42 > 4`. The test floors the bound in the same way.

**Spectral bounds for large `q`** (interval arithmetic,
`scripts/finite_hoffman.py`): `χ(𝔽_q²) ≥ 6` for `q = 59` and, by Weil, every
prime `q ≥ 67`; `χ ≥ 7` for `q = 71, 97, 101` and every prime `q ≥ 103`.

**A correction.** The proof of Proposition B (`χ(G_q) ≥ 6` for `q ≥ 53`) said
that Weil's bound covers `q > 62` and that 53 and 59 were computed. It did not
mention 61, which Weil's bound does not reach. The computation gives
`χ_f(G₆₁) ≥ 5.20`, so the statement stands; the proofs in both notes now name
61, and `tests/test_finite_planes.py` checks the three cases.

**Not yet** (solver values, not certified).
- **`𝔽₂₃² = G₂₃`.** The plain bound is 108.55. With the localizing matrices of
  a unit edge and a unit triangle, the conditional triangle inequalities and
  the target 106 in the corners, it is 107.04; proving `χ ≥ 6` this way needs
  `α ≤ 105`.
  Almost all of the gain comes from the triangle's localizing matrix (107.07
  with it alone; 108.39 with the edge's, 108.47 with the triangle
  inequalities, 108.55 with the target alone). A unit pentagon adds nothing.
- **`G₃₁ = 𝔽₃₁²`:** 200.89 against 192.2. **`𝔽₂₉²`:** 184.77 against 168.2.
- **`G₁₇`:** 64.56, and 63.33 with the conditional triangles and the
  localizing matrices, against 57.8.
- **Colourings instead of independent sets.** A 5-colouring says more than
  that each class is independent: recentred at a random point, with the other
  four colours in random order, the colour indicators have a component on the
  standard representation of `S₄`, which gives
  `[3 p_ABB(a, b) − p_ABC(a, b)] ⪰ 0`, and `p_ABC ≥ 0` on every triangle.
  (`p_ABB`: the other two vertices share a second colour; `p_ABC`: three
  colours.) A real 5-colouring of `𝔽₁₃²` satisfies every constraint, but the
  bound moves by about 0.01 at most (`G₁₇`: 64.556 to 64.545; `𝔽₂₃²`: 108.547
  to 108.542). Outside the
  rotation-invariant block the new condition reads `4 M₀ ⪰ M₁`, which the
  optimum of the plain programme already nearly satisfies
  (`scripts/experiments/threepoint_colouring.py`).
- **Larger `q`.** `𝔽₅₃²` has 12 827 triangle variables and `𝔽₆₁²` 19 501,
  against 8 625 at `q = 47`, where DSDP used 6 GB; not run. Seven
  colours for `𝔽₄₇²` would need the bound below 369 instead of 371.42; the
  triangle's localizing matrix might give it, but its blocks there have sizes
  up to about 740.

**`G₁₃`.** The anisotropic plane over `𝔽₁₃` was missing from the table of
`notes/local_colourings.md` §4. It is 6-colourable (SAT; the best linear
colouring needs 7), and the three-point certificate gives `χ(G₁₃) ≥ 5`. No
5-colouring turned up: tabu search stops at six monochromatic edges in six runs
of `2·10⁷` moves, and CaDiCaL ran 25 minutes without an answer. Independent
sets of 36 points exist, above `169/5`, so the bound on `α` cannot decide it.
kissat is running on the 5-colouring problem, with one edge pinned and value
precedence on the other colours. Its DRAT proof grew by 1.4 MB a second, too
fast to keep, so it runs without one; an answer of "unsatisfiable" would have
to be re-proved by cube and conquer with a checked proof per cube. Split into
1 024 cubes by `march_cu`, each cube takes kissat more than two minutes.

## Pre-release audit (26 September)

Before release 1.0.0, five independent reviews read the repository: the two
theorems and the note; the local colourings and `notes/rigidity.md`; the
certificates and data; the literature and attributions; and the consistency of
the documentation. A sixth check went back to the primary sources for every
new bibliographic claim. The mathematics of both theorems of the note stands.
What had to change:
- **Two results were not new.** `χ(ℚ(√−3, √−11)) = 4` follows from Fischer's
  theorem, since that field lies in `ℚ(i, √3, √11)`, the plane over
  `ℚ(√3, √11)`. For `χ(ℚ(√−3, √−11, √−247)) = 5`, Madore's argument for
  `ℚ(√3, √11)` (his Cor. 3.4, Lemma 4.5, Prop. 4.6) gives the upper bound at a
  place over 11, and Exoo–Ismailescu's graph lies in the field after a quarter
  turn. The entries "The gate in relation space, and the local criterion" and
  "The field of `five_rho7` is 5-colourable: reduction at 11" state them
  without that earlier work; the notes and READMEs now credit it.
- **The note overstated its checks.** It said the colourings had been tested
  on graphs of up to about 12 000 vertices, and that a second check had used
  PARI/GP; the repository recorded neither. The largest tested graph has 3 134
  vertices. `scripts/decompositions.gp` now recomputes the prime decompositions
  with PARI/GP, checked by `tests/test_decompositions.py`, and
  `tests/test_q311.py` now also checks `data/ei_rho7.json` and the inertness
  of the places over 2 in `ℚ(i, √3, √11)`.
- **A certificate.** The 803-vertex graph `five_247_c` has no 4-colouring:
  kissat's DRAT proof of the plain formula, 4 006 246 lemmas, checked by
  drat-trim in 463 s (`certificates/five_247_c_no4coloring.json`).
- **Local colourings.** In `notes/local_colourings.md` and `notes/rigidity.md`:
  - the Question of §6 was asked for a minimum of at most `χ(ℝ²)`, which made
    the step from `ℚ(√−3, √−7, √−11)` to `χ(ℝ²) ≥ 6` circular; it is now asked
    for a minimum of at most 6;
  - the three-point bounds at 17 and 41 are for the finite planes, level 1;
    the deeper levels map onto them and may need fewer colours, so "no local
    obstruction" holds only at level 1 there;
  - next to `√−3`, a non-split place can also have residue field `𝔽₃` (for
    example in `ℚ(i, √3)`) or `𝔽₈`; the claim "`q ≡ 5 mod 6` or `q = 2`" in
    "The field of `five_rho7` is 5-colourable: reduction at 11" was wrong;
  - the eigenvalues of `G_q` are Kloosterman sums, `λ(n) = −Kl(1, n; q)`, not
    Salié-type sums;
  - in "Blind edges, the level-2 plane at 17, and fields with no local
    obstruction", the list of `d` misses 21, 33 and 77 (the same field as
    `d = 1`); `Γ(F8) □ Γ(F8)` has the chromatic number of `Γ(F8)`, not 5; the
    places of `L16` over 3 and 7 have residue fields `𝔽₉` and `𝔽₄₉`, so the
    targets there are `H₉` and `H₄₉`; and the `L16` seed has 918 unit vectors,
    459 directions, not 471;
  - `chain35.json` reaches distance `√7` from its start, not 3.5;
  - `χ(G₁₇)` is 5 or 6: SAT finds no 4-colouring and a 6-colouring.
- **Attributions.** Reduction modulo a prime goes back to Woodall (1973) and
  Fischer (1990), and extension by cosets to Fischer's Theorem 1 (1990). The
  spectra of the finite planes are Medrano–Myers–Stark–Terras's (1996), and
  Galois symmetry between distances is Tao's (Polymath16, thread 7). Exoo and Ismailescu
  had a 103-vertex graph with edges at 1 and `2/√3` and no 4-colouring (Polymath16, thread
  3, comment 4161). The reduction to two-distance witnesses is Exoo–Ismailescu's (arXiv
  1805.00157 and 1805.06055), not stated in 1909.13177. Cranston–Rabern had
  also asked about `ℚ(√3, √11)`.
- **Code.** `scripts/tabucol.py` and `scripts/quotient.py` ran their whole
  experiment when imported; they no longer do. The time limits of
  `hn.coloring` never stopped CaDiCaL, the default solver: pysat's interrupt
  does not reach it (Glucose and MapleChrono stop at once). A limited solve now
  runs CaDiCaL in a separate process. The full test suite had waited hours on
  de Grey's graph under a nominal 30-minute limit; its slow tests now have a
  four-hour limit that holds. The maintained scripts write to
  `HN_OUT` (default `/tmp/hn`) instead of this session's scratch directory, and
  the exploratory scripts name `/tmp/hn` too (a rewrite checked to change no
  other part of their syntax trees).
- **Certificates and data.** The review of the certificates and data rebuilt
  them from their coordinates, and every mathematical claim it could check
  holds. What was wrong was in the descriptions:
  - `certificates/five_247_c_no4coloring.json` and the certificates README
    called `five_247_c` a subgraph of `five_247.json`; only 317 of its 803
    points lie there;
  - `five_247_b.json` was built from `Sa` cut to 327 vertices, not 340: that
    peel, glued to its 120° image with overlap 178, reproduces the file's
    476-point union exactly;
  - the sixteen further points of `pressure3_witness_47.json` lie at
    (9 ± √33)/6, not (3 ± √33)/6 ("The machine that makes pressure, taken
    apart");
  - `five_tuned_16` and `five_rho7` share 404 points, 402 of them the carrier
    they both contain, so their union has 4 081 + 2 403 − 404 = 6 080 points;
  - the kissat run on de Grey's formula without the pinned triangle was
    stopped after 110 minutes without a verdict (Status);
  - `α(G₁₃) ≤ 42.64` gives `χ(G₁₃) ≥ 5` only because `α` is an integer:
    `α ≤ 42 < 169/4`;
  - in nine data files the coordinates generate a smaller field than
    `field_generators` names; the index now gives the field of the
    coordinates.
- **Checks added.** `scripts/check_no4.py` rebuilds each of the 27 graphs in
  `data/` said to have no proper 4-colouring, pins one triangle, and has
  drat-trim check kissat's DRAT proof: all 27 are verified
  (`certificates/data_no4_checks.txt`). drat-trim logs are now stored for the
  Moser spindle, the 19-vertex graph, the two pressure certificates, the two
  multi-distance witnesses and the forced pair of Exoo–Ismailescu's graph H.
- **Code, found by the full test run.** `scripts/six.py` shadowed the `six`
  package whenever a test put `scripts/` first on the import path, and two
  tests failed; it is now `scripts/degrey_forced_pair.py`. `hn.cli verify`
  printed `VERIFIED` even when drat-trim was missing and the proof had not
  been checked; it now prints the solver's `UNSAT` and exits with status 2.
  `hn.cli demo` and `degrey`, `scripts/ei_rebuild.py` and
  `scripts/orbit_witness_test.py` no longer write into the repository.

## The four-colour growth in `ℚ(√3, √5)`: its hard step is 4-colourable (26 September)

The growth in `ℚ(√3, √5)` of 25 September (`MODE=same`) tries to make the
vertices 0 and 10 585, at squared distance 3, alike in every 4-colouring. At
14 148 points and 51 727 edges its solver calls ran out of time, and the step
was left undecided. kissat, given eight hours on it, found in about five hours
a 4-colouring in which the two vertices differ. The colouring is proper on all
51 727 edges, recomputed exactly. The pair is not forced at this size, and
`4 ≤ χ(ℚ(√3, √5)²) ≤ 5` stands.

## `α(G₁₇)`: the best sets are rosettes (26 September)

`χ(G₁₇) ≥ 6` would follow from `α(G₁₇) ≤ 57`, since `5 · 57 < 289`. The place
above 17 would then no longer exclude six colours for `ℚ(√−3, √−7, √−11)` at
level 1 (`notes/local_colourings.md` §5). Plain SAT on "58 independent points"
did not finish, so the search was cut down first.

- **Symmetry.** `Aut(G₁₇)` has order 10 404 = 289 · 36, the affine orthogonal
  group, counted by individualisation and refinement. Lex-leader clauses help:
  - there is one for every group element, on the first positions of a vertex
    order that starts with 0 and one whole circle;
  - they keep a formula satisfiable if it was;
  - on `G₁₁` they bring the proof of `α ≤ 28` from 91 s to about 8 s; longer
    prefixes are slower.
- **Symmetric sets.** No independent set of 58 points is invariant under a
  rotation of order 3. The involution `z ↦ −z` and the two kinds of reflection
  were left undecided after ten minutes each.
- **The rosette.** Two kissat runs found 57-point sets, one with symmetry
  breaking and one without. Both lie in the same orbit (stabiliser of order 2).
  The set is a *rosette*:
  - a point `u`;
  - the whole circle `N(z − u) = 12`, 18 points with no unit distance among
    them;
  - 38 points on the circles `N = 3, 4, 5, 6, 9, 14` around `u`.

  It is `ROSETTE` in `scripts/g17_alpha.py`.
- **Part A.** An independent set that contains a point and its whole circle
  `N = c` has at most 57 points.
  - Only the seven circles with no unit distance inside can occur
    (`c = 4, 5, 9, 11, 12, 14, 15`).
  - The other points then lie among the 90 or 108 vertices adjacent to none of
    the 19, and at most 38 of those are independent.
  - kissat and drat-trim verify all seven cases
    (`certificates/g17_part_a_checks.txt`). For `c = 12` the 38 are reached, by
    the rosette.
- **Part B, open.** What remains is an independent set of 58 points containing
  no point together with its whole circle. `g17_alpha.py --write-b` writes it
  with vertex 0 pinned: 2 206 variables, 21 363 clauses.
  - march_cu cut it into 280 cubes, and 270 of them are refuted in under a
    minute each.
  - The other ten gave no answer in 60 s. Cut again, recursively, they produced
    hard cubes faster than they closed: 2 056 refuted leaves and 2 151 open
    cubes when the run was paused.
  - kissat has run on the whole formula for two and a half hours without an
    answer. Runs on each of the ten hard cubes have started.
- **What the rosette suggests.** Suppose every independent set of 57 points
  contained a point together with its whole circle. A 58-point set contains
  57-point ones, so part A would give `α(G₁₇) = 57` at once. The smaller planes
  behave differently: the largest sets found in `G₁₁` (28 points) and `G₁₃` (36
  points) contain no whole circle.

  > **Corrected later** (27 September). For `G₁₃` this is wrong. A search found
  > independent sets of 36 points in 15 orbits under its 4 732 automorphisms,
  > and 11 of them contain a point together with a whole circle: two the circle
  > N = 7, and nine both circles N = 9 and N = 11. The other four contain none.
  > (We do not claim that these are all the orbits.) For `G₁₁` it holds: its
  > independent sets of 28 points, the largest, fall into three orbits (a
  > complete enumeration by a SAT solver, without a proof certificate), and none
  > contains a point with a whole circle. So in neither plane does every largest
  > set found contain one. `scripts/experiments/largest_sets_whole_circles.py`
  > checks both.

`χ(G₁₇)` stays 5 or 6.

## Formal proofs of the two theorems (27 September)

- `lean/` proves both theorems of the note in Lean 4 with Mathlib (Lean and
  Mathlib v4.34.1): `Q23.chromaticNumber_eq_four` and
  `Q311.chromaticNumber_eq_four`. `#print axioms` lists only `propext`,
  `Classical.choice` and `Quot.sound` (`lean/axioms.expected`).
- The formal proof follows the note except at one step. The note reads the
  residue field of a prime above 2 from the decomposition of 2 in the ring of
  integers. Lean takes a valuation subring with 2 in its maximal ideal, from
  Chevalley's extension theorem, and computes its residue field directly:
  - over `ℚ(√2, √3)`, `π = (√2 + √6)/2 − 1` is a root of the 2-Eisenstein
    polynomial `X⁴ + 4X³ + 2X² − 4X − 2`, and `2 = π⁴ε` with `ε` a unit;
  - over `ℚ(√3, √11)`, 2 has two places, and the proof works at either: with
    `π = √3 − 1`, and a Hensel-type argument for `(1 + √33)/2`.
- The lower bounds are the 10-vertex chain of `data/chain23.json`, whose 16
  edges are proved to have length exactly 1, and the Moser spindle.
- CI (`.github/workflows/lean.yml`) builds the proofs, compares their axioms
  with `lean/axioms.expected`, and replays each file in Lean's kernel with
  `leanchecker`.
- The note is now typeset in LaTeX (version 5, five pages), with a figure of
  the 10-vertex graph and the citation audit's fixes.

## Citation audit (27 September)

An audit of the citations found credits missing, and some attributions and
bibliographic data wrong. The slips are fixed where they were made; this entry
lists them.

- **The 103-vertex graph** with edges at 1 and `2/√3` and no 4-colouring is
  Exoo's and Ismailescu's (Polymath16, thread 3, comment 4161), not
  Ismailescu's alone: fixed in "Pre-release audit (26 September)" and in
  `notes/literature.md`.
- **Speyer's thread.** His 2-adic 4-colouring of the Moser ring is in thread 2
  (25 April 2018, comment 4013), not thread 3; thread 3 (comment 4206) has his
  8-periodic variants. Fixed in "An open question closed" and "Where this work
  stands in the literature".
- **The fractional bound.** `χ_f(ℝ²) ≤ 4.36`, derived in "A whole avenue, closed
  with a reason" as if new, is Hochberg and O'Donnell's (Geombinatorics 2(4)
  (1993) 83–84). The entry now says so, and cites Croft (Eureka 30 (1967)
  22–26) for the set and Falconer (J. Combin. Theory Ser. A 31 (1981) 184–189)
  for `χ_m ≥ 5`.
- **The stalled LP line.** The same entry said that the LP line "had stalled for
  decades". It had not: the fractional lower bound has reached `χ_f(ℝ²) ≥ 4`
  (Matolcsi, Ruzsa, Varga, Zsámboki, arXiv:2311.10069). What stands is that no
  such bound can reach five.
- **Other fixes in this log.** Ambrus et al. is Math. Program. 207 (2024)
  303–327; arXiv:2502.01958 ("The upper bound, and why searching it is closed")
  is by G. Sokolov and V. Voronov; the opening table cites the Mosers' spindle,
  Canad. Math. Bull. 4 (1961) 187–189. In "Two-step distances, and the repulsive
  distance `2/√3`" the witness for `(1+√5)/2` now cites Owings, Tetiva and
  Huddleston (Amer. Math. Monthly 115(2) (2008) 170–172), and those for `√3` and
  `(√3+1)/√2` are credited to Polymath16, thread 14, comment 24460 (21 October
  2019), not to "Ágoston–Pálvölgyi".
- **The notes and the folder READMEs.**
  - `notes/literature.md`: Conjecture 8.1 is in arXiv:1805.06055, not
    1805.00157. The repulsion measurement is an empirical counterpart of
    the `p_d` of Polymath16's probabilistic formulation (Tao, thread 7, comment 4893; Ágoston,
    arXiv:2112.07665). Woodall, Benda–Perles, De Neve et al. and
    Bannai–Shimabukuro–Tanaka are now cited, and Keleti et al. and DeCorte et al.
    as earlier linear-programming bounds with triangle constraints.
  - `notes/local_colourings.md` and `notes/rigidity.md` now cite de Bruijn–Erdős
    (with Moorhouse's Thm 1.2) for `χ(ℝ²) = sup_K χ(Γ(K))`; Madore (Prop. 3.2,
    ¶6.6) at Proposition A and Proposition 10; Hoffman (1970) and, for the
    ratio form, Haemers (2021); Weil (1948); Delsarte (1973); Stiemke (1915);
    Croft; Falconer; Molloy; Alon–Krivelevich–Sudakov; Law–Lee for value
    precedence; Heule–Kullmann–Wieringa–Biere for cube and conquer;
    Bannai–Shimabukuro–Tanaka, Keleti et al. and DeCorte et al. in §14; Lean 4
    and Mathlib.
  - `notes/worker_jobs.md` credits the witnesses as above, with De Neve et al.;
    `data/README.md` names arXiv:1909.13177; `scripts/README.md` cites
    Hertz–de Werra, Galinier–Hao and Fincke–Pohst; `tests/README.md` cites Croft
    and Hochberg–O'Donnell.

## Statuses: what Hoffman's bound already proves (27 September)

An internal review of a draft paper found statuses in the notes that claimed
less than the repository proves, and one conditional with a hypothesis left
out.
- **No 4-colouring of `𝔽₂₃²` and `𝔽₃₁²`** follows from Hoffman's bound in
  interval arithmetic: `α ≤ 131 < 529/4` and `α ≤ 240 < 961/4`
  (`scripts/finite_hoffman.py --inert 23 31`; for `q ≡ 3 (mod 4)` these planes
  are `G₂₃` and `G₃₁`). The notes gave SAT. The margin at 31 is small, a quarter
  of a point, but the eigenvalues are enclosed rigorously.
- **`χ(G₅) ≥ 4` and `χ(G₃) ≥ 3`** follow in the same way (`α ≤ 7 < 25/3`,
  `α ≤ 3`). For `G₇`, `G₁₁`, `G₁₃`, `G₁₇` and `G₁₉` Hoffman's bound gives only
  3 or 4, and the lower bounds there stay as they were.
- **The planes over 2.** `Cay(𝔽₁₆, μ₅)` is the Clebsch graph, whose independence
  number is 5 `< 16/3`, and `Cay(𝔽₆₄, μ₉)` contains `K₄` (the subfield `𝔽₄`,
  since `μ₃ ⊂ μ₉`). Only their 4-colourings still come from SAT.
- **Linear colourings of `𝔽₁₇²`** need six colours by an exhaustive count: the
  nine admissible circulants `{αx + βy : x² + y² = 1}` all have independence
  number at most 3, and `17/3 > 5`.
- **A conditional, completed.** "`ℚ(√−3, √−7, √−11)` would be 6-chromatic as soon
  as its local planes at 17 and 41 need six colours at every level" also needs
  its other non-split places, above 83, 101, …, at every level. At level 1 that
  is Weil's bound; at the deeper levels it rests on the character-sum estimate
  of Proposition 12 in `notes/rigidity.md`, which is sketched, not proved.
  `notes/local_colourings.md` §6 and `notes/rigidity.md` §11 now say so.

`tests/test_finite_planes.py` checks the first and the fourth item.

The same review noted that several upper bounds rest on colourings that a SAT
solver finds and nothing stores: those of `G₃`, `G₄`, `G₅`, `G₇`, `G₈` and `G₁₃`,
and of `H_q` for `q ≤ 16` other than 13. They are now in
`data/small_plane_colourings.json`, and `tests/test_small_plane_colourings.py`
rebuilds each graph and checks each colouring on every edge, with the lower
bounds that need no solver (an odd cycle in `G₃`, the Clebsch graph's
independence number 5, Hoffman's bound for `G₅`, `K₄` in `G₈`).

## `α(G₁₃) = 36` (27 September)

`G₁₃` has 169 vertices, independent sets of 36 points and a 6-colouring, and the
three-point bound gave `α ≤ 42`, so `χ(G₁₃)` was 5 or 6 (`local_colourings.md`
§4). Unlike `G₁₇`, bounding `α` cannot decide it: five classes of 36 points
would hold 180 vertices. The plan was to settle `α` first, and then the sizes
the largest class of a 5-colouring could have. An independent review of the
plan checked the case split and the encodings before the run.

- **The case split.** A set of 37 independent points extends to a maximal one,
  which is dominating. Either that set contains a point together with its whole
  circle `N = c` for one of the independent circles `c = 6, 7, 9, 11`, or it
  does not. In the first case the point is translated to 0, and four small
  formulas (`E37_A_c`) fall in under a second each. The second case is invariant
  under the 4 732 automorphisms, so lex-leader clauses on the first 25 vertices
  of `lex_order()` break the symmetry. Its formula, E37_B (114 055 variables and
  351 802 clauses, mostly the chains), was cut by `scripts/g13/cuber2.py` into a
  tree of 4 822 cubes, 14 decisions deep along the same order.
- **The run.** Every leaf fell to kissat within 120 s, with a DRAT proof
  checked by drat-trim: 3.4 hours of kissat and 3.1 of drat-trim, 1 hour 41
  minutes on one machine with four jobs, as one share of a computation on
  several cloud machines. The proofs (22 GB) were deleted after the checks.
- **The checks.** The share's log was checked on another machine: the five
  formulas written again by the code have the SHA-256 of the logs, the cube
  file is a cover, and every leaf formula has a VERIFIED line. An audit that
  reads the five formulas alone (`scripts/g13/g13_audit.py`) found every clause
  as intended, and every chain on an automorphism. Then `scripts/verify_g13.py`,
  on a third machine and in about two hours with four jobs, rebuilt all 4 826
  formulas, refuted each again with kissat and had drat-trim and cake_lpr check
  every proof; cake_lpr also checked the proof that the leaves cover every
  assignment. So `α(G₁₃) = 36` (`notes/g13.md`), and since `G₁₃` is
  vertex-transitive, `χ_f(G₁₃) = 169/36`.

`χ(G₁₃)` is still open. A 5-colouring would have a largest class of 34, 35 or
36 points, and the same machines are refuting one formula for each size
(`F34`, `F35`, `F36`: the largest class is dominating and lex-leader, and the
other colours are ordered by value precedence). `F34` is the hard one: kissat
reached 120 s on 381 of its 4 823 leaves, against 2 to 4 per cent of the leaves
of the other two, and those leaves are being split again.

> **Correction (29 September).** The leaves of `F36` and `F35` on which kissat reached 120 s
> were 29 and 80 of 4 823 (0.6 and 1.7 per cent), not 2 to 4 per cent. The final count for
> `F34` is 380.

## Earlier work on the 2-adic colouring of real fields (28 September)

A literature search before new announcements found a public repository from July 2026:
*A 2-adic obstruction to 5-chromatic unit-distance graphs, and the exact chromatic number of the plane over
ℚ(√3, √11)* ([MildlyMeticulous/hn-2adic-obstruction](https://github.com/MildlyMeticulous/hn-2adic-obstruction);
work dated 21–22 July, repository created 30 July; not refereed, no arXiv version).
- Its Theorem A: if `K(i)` has a conjugation-stable valuation ring over 2 with residue field `k`, then
  `χ(K²) ≤ |k|`. This is the reduction of `z = x + iy` at a place over 2 that our note uses.
- Its Corollary B′ covers the field generated by all `√d` and `√(2d)`, `d` squarefree and `≡ 1, 3 (mod 8)`.
  That field contains `ℚ(√2, √3)` and `ℚ(√3, √11)`, so both upper bounds of our note were available there.
- It proves `χ(ℚ(√3, √11)²) = 4` without citing Fischer (1994), and does not state the case `ℚ(√2, √3)`.

We found it after the note had been sent out, as with Fischer's paper. What remains ours is the explicit
statement for `ℚ(√2, √3)` with its lower bound, and the Lean proofs. The front page, `notes/literature.md`
and the note (version 6) now say so. The same search also found that Dúcz and Varga
([arXiv:2606.28157](https://arxiv.org/abs/2606.28157), June 2026) proved that the fractional chromatic number
of the plane is larger than 4.

## The 509-vertex record: nine routes, none below 509 (27–28 September)

We tried to beat Parts' record, a 5-chromatic unit-distance graph with 509 vertices
([arXiv:2010.12665](https://arxiv.org/abs/2010.12665)). **No route got below 509.** The work is on the branch
`claude/record-parts` (not merged; its `record-attempt/README.md` lists every file), with one branch per route,
`claude/record-r1` to `claude/record-r9`. (These working branches are in the private development repository
and are not published.)

- **Parts' construction, rebuilt** from the paper's definitions alone: `L727 ∪ ρS361` (1 087 points, no
  4-colouring, drat-trim VERIFIED), and from his orbit tables the region `W = W_L ∪ ρW_S` (775 points) that
  contains his graph. Our reduction reached 571 vertices; Parts reached 568 at the same stage, then 509 by an
  exact reduction.
- **His pieces are tight.** `L374` did not shrink under large-neighbourhood search against `ρS136`; an exact
  search of `W_S` (and of a larger region) found no `S` smaller than his `S136` against `L374`; and the exact
  minimum on his accumulative graphs `A412`, `A406 + A403` and `A406 + A451` against `ρS136` is 509.
- **Other joins.** Of the 15 835 rotations that place `W_S` against `W_L`, only Parts' 12 give a graph with no
  4-colouring (a complete scan). A 2-adic screen (a join whose rotation is a unit at a place above 2 is
  4-colourable) rules out 15 451 of them without a solver; for spindle rotations it is the first half of
  Nedelcu's divisibility law (preprint of 20 September 2026, found after we wrote ours).
- **Other radii, other fields.** Parts' construction at the other admissible radii gives graphs of 571 to 893
  vertices; our own families (`ℚ(√3, √11, √247)` and the 803-point family) need forcing sets of at least 273
  points, hence at least 545 vertices.
- **New graphs, not records:** a 5-chromatic graph with 980 vertices on Parts' `L374` without his rotation,
  from nine turned copies of `W_S` (exact edges, drat-trim VERIFIED twice, vertex-critical), and a
  vertex-critical 5-chromatic graph with 819 vertices in `ℚ(√3, √5, √11)` from colouring-guided growth.

The record stays at 509.

## `χ(G₁₃) = 6` (29 September)

The computation announced under "`α(G₁₃) = 36`" is done: `G₁₃` has no proper
5-colouring, so `χ(G₁₃) = 6` (`notes/g13_chi.md`). The lower bound needed more than
`α`: five classes of 36 points would hold 180 vertices.

- **The case split.** In a 5-colouring whose largest class is as large as
  possible, every largest class is dominating, or a vertex could join it. Its size
  is 34, 35 or 36. An automorphism makes one such class lex-leader on the first 25
  vertices of `lex_order()`, and then the other colours are renamed by first
  appearance. One formula for each size (`F36`, `F35`, `F34`) says this. An
  independent review before the run found the lemma and the encodings sound, and
  the planned check of the logs not; `verify_plan_D.py` replaced that check.
- **The run.** Each formula was cut into 4 823 leaves of at most 14 decisions, and
  each leaf refuted by kissat within 120 s, with a DRAT proof checked by
  drat-trim, or split again. The first re-splits did not split: `cuber2.py` did
  not see what the unit clauses of a leaf imply, so they only solved each leaf
  again with a longer limit. From 21:20 on 27 September, plan E passed those
  clauses as assumptions and cut each remaining leaf into up to 256 new ones. In
  all, 136 548 leaves of the three formulas were certified,
  123 542 of them for `F34`, in 644 re-split formulas: kissat
  took 342.1 hours and drat-trim 458.4 on the lines that
  certify them, on several dozen cloud machines until 29 September. At the end,
  machines that had finished helped the slowest shares from the other end, and
  one sub-leaf of leaf 430 of `F34`, where no variable of colour 0 was left to cut
  on, was re-split on the variables of colours 1 and 2.
- **The checks.** The logs of every share were merged, and `verify_plan_D.py`
  found every leaf of every tree certified. `scripts/verify_g13_chi.py` does the
  same from the archive `certificates/g13_chi_certlogs.tar.gz`. The tests read the
  three formulas: every clause is of a known kind; the counts and the chains pass
  the functions of the audit of `α`; and on colourings built from maximal
  independent sets, and on colourings far from any normal form, the clauses that
  fail are exactly those that their meaning predicts.

Not done: an audit of `F34`, `F35` and `F36` from their text alone, as for the
formulas of `α`; a second check of the proofs by cake_lpr; a proof in Lean.

## A Moser-spindle-free 5-chromatic graph with 852 vertices (28–29 September)

J. K. Haugland's heptagon graph ([arXiv 2608.04542](https://arxiv.org/abs/2608.04542), August 2026) is a
5-chromatic unit-distance graph with 2 131 vertices and no Moser spindle. Its edges use 84 unit vectors
`D = μ₄₂ ∪ ω·μ₄₂` of `ℚ(ζ₂₁)`. We asked where his construction is forced to leave its lattice
(`notes/flat852.md`).

- **Why the mirror.** Reduced at the places above 2, the 84 vectors of `D` fall into only two of the three
  cosets of `μ₂₁` in `𝔽₆₄^*`, and 42 linear maps `𝔽₆₄² → 𝔽₂²` vanish on none of them. So every graph with
  edges in `D` is 4-colourable: the reduction of `notes/local_colourings.md`, which at a place above 2 is
  Theorem A of hn-2adic-obstruction. Haugland's six colourings of his lattice are among these maps. The
  mirror vectors `ω̄·μ₄₂` reduce to the third coset, and with them no such colouring exists.
- **The search.** Colouring-guided growth from Haugland's 21-point graph and its mirror image, with the 126
  directions `U = D ∪ D̄`: after about 30 rounds, 1 023 points had no 4-colouring (kissat, drat-trim
  VERIFIED). The clauses of the drat-trim core named 850 vertices. With the fixed triangle and one peel of
  the 4-core, this gave `core852`: 852 vertices and 4 487 edges.
- **The checks.** Every edge was recomputed in exact arithmetic in `ℚ(ζ₂₁)`, and a stored 5-colouring is
  proper. No 4-colouring, twice: the formula of the search (kissat 25 minutes; drat-trim 34 minutes on a
  proof of 954 MB) and a second encoding written by separate code (kissat 19 minutes; drat-trim 34 minutes
  on 1.0 GB). A Moser spindle would need `√−11` in `ℚ(ζ₂₁)`, whose quadratic subfields are `ℚ(√−3)`,
  `ℚ(√−7)` and `ℚ(√21)`.
- **Comparison.** The spindle-free 5-chromatic graphs we found have 2 131 vertices (Haugland), 1 441 (cited
  by him), 1 435 (posted on 9 September) and 1 299 (posted on GitHub by zach7036). A smaller one may exist
  that we did not find. The record with spindles allowed is still Parts' 509; `core852` does not approach it.

Not done: vertex-by-vertex minimisation (a first pass, with one selector per vertex, did not finish in 33
minutes and was stopped), so the graph is not known to be vertex-critical. Nobody outside the project has
refereed it.

## Real quadratic planes that need four colours (1 October)

For squarefree `d`, the plane over `ℚ(√d)` needs 2 colours when `d ≡ 1, 2 (mod 4)` (Johnson 1987;
Moorhouse 2010, §8), and at most 3 when `d ≡ 0, 1 (mod 3)` (Fischer 1990). So only `d ≡ 11 (mod 12)` can
need four, and for those the known lower bound was 3. `ℚ(√47)`, with `3 ≤ χ ≤ 5`, had resisted our
experiments of 25 September (balls of up to 2 248 121 points were 3-colourable). We asked whether a richer
set of directions changes that (`notes/quadratic_planes.md`).

- **The method.** A point is `((a + b√d)/D, (c + e√d)/D)` with integers `a, b, c, e`; two points are at
  distance 1 exactly when two integer identities hold. For a denominator `D` we took every unit vector with
  denominator dividing `D`: 108 of them for `d = 11, 23, 47, 59, 191` (`D = 30, 120, 240, 210, 240`), 140 for
  `d = 71` (`D = 120`), 148 for `d = 119` (`D = 240`), 132 for `d = 239` (`D = 480`), 140 for `d = 359` (`D =
  600`), 116 for `d = 431` (`D = 600`), 196 for `d = 131`, 212 for `d = 179` (`D = 390`) and 276 for `d = 35`
  (`D = 390`). Colouring-guided growth: start from the sums of at most two directions, 3-colour the graph
  (tabucol, else kissat), add the points whose neighbours already see all three colours, repeat.
- **The gates.** The first runs over `ℚ(√47)`, with the 44 vectors `s/s̄` for `s` with coefficients in
  `{−1, 0, 1}`, built only bipartite graphs. For `d ≡ 7 (mod 8)` such vectors are integral at a place
  above 2 with residue field `𝔽₂`, where the unit graph is a perfect matching. At 3, when `d ≡ 2 (mod 3)`,
  integral vectors map to `H₉`, which is 3-colourable. The sets above contain vectors that are integral at
  neither place, such as `(1 + 7i√47)/48`, from Pell's equation `48² − 47·7² = 1`.
- **The growth.** kissat found no 3-colouring after 1 round for `d = 11` (5 941 points), 12 for `d = 23`
  (7 539), 30 for `d = 47` (9 139), 18 for `d = 59` (7 972), 12 for `d = 71` (12 004), 7 for `d = 119`
  (12 211), 5 for `d = 191` (6 684), 26 for `d = 239` (10 682), 30 for `d = 359` (11 901), 96 for `d = 431`
  (10 217), 14 for `d = 131` (21 895), 8 for `d = 179` (24 785) and 4 for `d = 35` (39 265); each run took
  under four minutes. For `d = 35, 131, 179, 239, 359, 431` we used a variant (`grow3r.py`): when no candidate
  is blocked, it 3-colours the graph again from scratch, and if still none is blocked it adds candidates whose
  neighbours see two colours. We kept the vertices whose clauses lie in the drat-trim core of a checked proof,
  then deleted vertices one at a time while the rest stayed not 3-colourable. This left vertex-critical graphs
  with 106, 686, 872, 462, 674, 469, 143, 394, 650, 511, 741, 344 and 361 vertices. For `d = 431` a faster
  shrinking (`min3fast.py`: several solver seeds per core, the two vertices of the fixed edge always kept in
  the core, tabu search before kissat) took nine minutes.
- **The checks.** For each graph: every point and edge in exact integer arithmetic, the edges are all the
  unit pairs, there is no triangle, a proper 4-colouring, a proper 3-colouring of the graph minus each
  vertex, and no 3-colouring, twice: kissat answered UNSATISFIABLE and drat-trim VERIFIED the proof, for the
  stored formula and for a second encoding written by separate code. `scripts/verify_quadratic_planes.py`
  repeats all of it.
- **Upper bounds.** `11, 23, 71, 95, 155, 179, 191, 239, 263, 359, 431, 599, 935` are squares modulo 7 and `35 = 5 · 7`, `119 = 7 ·
  17`, `455 = 5 · 7 · 13`, `959 = 7 · 137`, so Moorhouse's reduction modulo a prime of norm 7 (his Lemma 8.2) gives `χ ≤ χ(𝔽₇²) = 4`; `59, 131, 251 ≡ 3
  (mod 8)` give `χ ≤ 4` by Fischer's Theorem 10; `47 ≡ 5² (mod 11)` gives `χ ≤ χ(𝔽₁₁²) = 5`. So `χ = 4` for `d
  = 11, 23, 35, 59, 71, 95, 119, 131, 155, 179, 191, 239, 251, 263, 359, 431, 455, 599, 935, 959`, and `4 ≤ χ(ℚ(√47)²) ≤ 5`. With the known results,
  `χ(ℚ(√d)²)` is now known for every squarefree `d < 83` except `d = 47`.
- **An incident.** The first certification runs for `d = 23` and `d = 47` ran at the same time and wrote
  their DRAT proofs to the same temporary file. We stopped both, gave the temporary files distinct names,
  and ran both certifications again from the start. The certification of `d = 11` had run alone.
- **The literature.** We found no real quadratic field known to need four colours. hn-2adic-obstruction
  proves the upper bound 4 for `d ≡ 3 (mod 8)` again and finds odd cycles over `ℚ(√11)`. Cohen's
  conjecture (University of Chicago REU paper, 2007) that `ℚ[α] ⊂ ℂ` is 3-colourable for every quadratic
  `α` is about a set of dimension 2 over `ℚ`; reduction at a ramified prime proves it, so the theorem above
  does not contradict it. A second pass the same day added Moorhouse's talk of 2010 (which asks what can
  be said about `χ(ℚ(√d)²)` and about `χ(ℚ(√47)²)`), Axenovich et al. (2014, Theorem 2.2: the upper
  bounds), Currie and Eggleton, Bardestani and Mallahi-Karai, arXiv abstracts, MathOverflow and
  Mathematics Stack Exchange. None of them has a lower bound above 3 for a real quadratic field. Johnson
  (1987), Chilakamarri (1993), Benda and Perles (2000) and Soifer's book (2024) we could not read; the list
  is in `notes/quadratic_planes.md` §1.
- **Where it fails.** In the first runs, for `d = 35, 83, 95, 107, 131, 155, 179, 203`, with one to six
  denominators each (60 to 212 directions), the growth stopped: the 3-colouring extended to every candidate
  point (or, for `d = 179`, the starting graph was already larger than the limit of the run). Two of these
  failures have a reason. A third gate, at 5, works like the one at 3 when `d ≡ 0, 1, 4 (mod 5)`: the
  residue graph is `H₅`, which is 3-colourable. For `d = 35` and `D = 174` every direction is integral at
  the places above 5, and for `d = 83` and `D = 410` at the places above 3. The others we did not
  understand; the runs for `d = 23` and `d = 59` had started from graphs of the same shape and gone on.
- **Larger direction sets.** With the 276 directions of denominator dividing 390, the variant reached a graph
  over `ℚ(√35)` with no 3-colouring in 4 rounds, and with 196 and 212 directions ones over `ℚ(√131)` and
  `ℚ(√179)` in 14 and 8 rounds (above). So the failures were, at least for these three fields, a limit of the
  search.
- **Smaller witnesses.** A second shrinking, with one incremental SAT solver (CaDiCaL 1.5.3 through PySAT: a
  selector literal per vertex, each test a solve under assumptions, and the core of failed assumptions of
  every refutation as the new vertex set) and up to 400 random deletion orders per grown graph
  (`min3multi.py`), gave smaller vertex-critical graphs, which replace the first ones: 106 → 94 vertices for
  `d = 11`, 686 → 660 for `d = 23`, 650 → 580 for `d = 35`, 462 → 406 for `d = 59`, 674 → 611 for `d = 71`,
  469 → 399 for `d = 119`, 511 → 356 for `d = 131`, 361 → 259 for `d = 179`, 143 → 100 for `d = 191`, 394 →
  355 for `d = 239`, 741 → 715 for `d = 359`, 344 → 331 for `d = 431` and 872 → 816 for `d = 47`. Each was
  certified again from scratch by `certify_q.py`, and checked again by the checker with the solvers. On
  `ℚ(√431)` the incremental solver took 18 seconds where `min3fast.py` had taken nine minutes.
- **`ℚ(√155)`, the same evening.** The growth with `D = 390` (148 directions, the variant `grow3r.py`) stopped
  after 46 rounds at 19 061 points with no 3-colouring. One pass of `min3inc.py` gave a vertex-critical graph
  with 1 813 vertices and 5 041 edges. Its certification first called kissat once per vertex for the
  3-colourings of `G − v`; at about a minute per vertex, under load, that would have taken more than a day.
  So `certify_q.py` now finds them with one incremental CaDiCaL solver, with a selector per vertex as in
  `min3inc.py`, and by rotation: if in a 3-colouring of `G − v` exactly one neighbour `w` of `v` has colour
  `k`, giving `v` colour `k` and dropping `w` 3-colours `G − w`. Every colouring is checked before it is
  stored, and the checker checks them all again. Here this took 753 solver calls and 15 minutes; on the
  816-vertex graph over `ℚ(√47)`, 315 calls and 21 seconds. Certified: both encodings unsatisfiable with
  drat-trim VERIFIED, and the checker, run with the solvers, wrote its own formula and verified it again
  (40 seconds). `155 ≡ 1 (mod 7)` is a nonzero square, so Moorhouse's Lemma 8.2 gives `χ ≤ 4` (and
  `155 ≡ 3 (mod 8)`, so does Fischer's Theorem 10). So `χ(ℚ(√155)²) = 4`. A second shrinking, of the graph
  grown with `D = 510` (148 directions; 38 rounds, 15 913 points), gave a vertex-critical graph with 1 281
  vertices and 3 526 edges, certified in the same way (519 solver calls) and checked again by the checker
  with the solvers. It replaces the first as the published witness.
- **`ℚ(√95)`.** The graph grown at noon with `D = 480` (132 directions, `grow3r.py`; 43 rounds, 12 477
  points) was shrunk by `min3inc.py` to a vertex-critical graph with 1 404 vertices and 3 780 edges and
  certified (both encodings unsatisfiable, drat-trim VERIFIED; 613 solver calls for the colourings of
  `G − v`). The checker, run with the solvers and cake_lpr, verified it again. `95 ≡ 4 (mod 7)` is a nonzero
  square, so `χ ≤ 4`, and `χ(ℚ(√95)²) = 4`: the fourteenth field.
- **Why `d = 83, 107` resist.** Three more direction sets fail at the gate at 3 (`d = 83` with `D = 410` and
  `1230`, `d = 107` with `D = 870`; for the last two, `Cay(M/3M, U)` is 3-colourable). A divisor 3 of `D` is
  not enough: a direction with 3 in its denominator needs a partner prime (7, 11, 17 or 31 for `d = 83`; 11,
  13, 19 or 23 for `d = 107`), because the primes above 3 are not principal in `ℚ(√−d)`. Without a gate,
  runs with `D = 714, 1122, 1428, 1530` (`d = 83`) and `D = 1170, 2442` (`d = 107`) still stopped with a
  colouring that extends to every candidate. Those colourings are not periodic modulo `mM` for `m ≤ 60`.
  The shortest odd cycle has length 9 for `d = 83, D = 510` and `d = 107, D = 390`, and 5 or 7 for every
  direction set that succeeded; the share of points at 3 steps that are also at 4 steps (each closes an odd
  walk of length 7) is 0.03–1.6 % for the failed sets of `d = 83, 107`, against 0.6–78 % for the successful
  ones; the ranges overlap, so this is no criterion (`oddmitm.py`, `oddcount.py` and `colstruct.py` in
  `data/quadratic_planes/scripts/`).
- **`d = 83, 107, 203`.** Growth runs with up to 180 directions found only 3-colourable graphs. For `d = 83`
  no gate explains it: with `D = 510` (108 directions) there is no proper 3-colouring periodic modulo `mM`,
  where `M` is the lattice the directions span, for `m ≤ 10` or `m = 12`, nor with `D = 1530` (180
  directions) for `m ≤ 8` (`periodicq.py`). A run for `d = 107` with `D = 1170` (180 directions), which had
  stopped on the collision of keys, ran again and found only 3-colourable graphs (121 rounds, 20 356 points).
  Runs with 324 directions (`d = 83`: `D = 2958, 3570`; `d = 107`: `D = 2262, 2886`), and longer runs with 60
  soft rounds (`d = 83`, `D = 1122`; `d = 107`, `D = 2442`; up to 26 535 points), stopped in the same way.
- **More fields (night of 1 to 2 October).** `prescreen.py` looked at fifteen more `d ≡ 11 (mod 12)` with a
  known upper bound 4 (227, 251, 263, 287, 299, 323, 347, 371, 395, 407, 419, 443, 455, 467, 491), with 13
  denominators each: the number of directions, the gates of §3 of the note, and the shortest odd closed walk.
  For eight of them some denominator has every gate open and an odd closed walk of length at most 7. The
  first run, `d = 251` with `D = 390` (116 directions), found a graph with no 3-colouring in 9 rounds (9 209
  points, under two minutes); `min3inc.py` shrank it in 4 seconds to a vertex-critical graph with 291 vertices
  and 715 edges, certified like the others and checked again by the checker with cake_lpr. `251 ≡ 3 (mod 8)`,
  so Fischer's Theorem 10 gives `χ ≤ 4`, and `χ(ℚ(√251)²) = 4`. The others ran with `scan_r5.sh` and
  `shrink_worker.sh`. `d = 455 = 5 · 7 · 13` with `D = 780` (68 directions, the smallest set we used) found a
  graph with no 3-colouring in 16 rounds (2 930 points, 21 seconds). `min3inc.py` shrank it to 77 vertices;
  `min3multi.py` with 400 random orders to 74 vertices and 161 edges (4 000 orders found nothing smaller),
  certified like the others and checked again with cake_lpr. It is the smallest of the graphs. `455 ≡ 0
  (mod 7)`, so Moorhouse's Lemma 8.2 gives `χ ≤ 4`, and `χ(ℚ(√455)²) = 4`. `d = 287, 407, 263` (`D = 780`) ran
  out of time with 3-colourable graphs of 21 854 to 27 895 points, and `d = 491` (`D = 390`), `323` and `299`
  stopped with no blocked candidate. Of the pairs prescreened, exactly two have a closed walk of length 5 among
  their directions, five unit vectors with sum 0: `d = 251` with `D = 390` (and 780) and `d = 455` with
  `D = 780`, the two quick successes; for every other pair it checked, the prescreen found none shorter than 7.
- **Short odd cycles (2 October).** Five unit vectors with sum 0 give the plane graph a 5-cycle; with no
  triangles that is the shortest possible odd cycle. `odd_published.py`: of the published graphs, those with
  `d = 11, 35, 71, 119, 131, 191, 251, 455, 935` have one (and their `U_D` closes one), among them the three
  smallest (74, 94 and 100 vertices); the other nine have no odd cycle shorter than 7 and are on average
  twice as large. `scan5.py` lists, for each `d`, the denominators `D ≤ 4 000` with prime factors at most
  61, 40 to 400 directions, every gate open and a 5-cycle. There are none for `d = 83, 107, 203` (nor for 47,
  155, 179, 359, 227, 287, 323, 347, 371, 395, 419, 443, 467, 491 and most `d` up to 995); there are 14 for
  `d = 263` (from `D = 204`), three each for 299 and 407, two each for 599, 935 and 959, and some for 23,
  59, 95, 239 and 431. A 5-cycle is not enough: `d = 263` with `D = 816`, `299` with `D = 1110` and `2220`,
  and `407` with `D = 888` and `1776` stopped with no blocked candidate (4 009 to 10 714 points). But
  `d = 935 = 5 · 11 · 17` with `D = 1020` (84 directions) gave a graph with no 3-colouring in 24 rounds
  (6 496 points, 91 seconds); `min3inc.py` shrank it to 275 vertices and `min3multi.py` (400 orders) to 257
  vertices and 612 edges, certified like the others and checked again with cake_lpr. `935 ≡ 2² (mod 7)`, so
  `χ(ℚ(√935)²) = 4`. Then three more with 5-cycle denominators: `d = 263` with `D = 1020` (156 directions;
  12 rounds, 15 537 points, 183 seconds; shrunk to 438 vertices, then to 394 over 250 orders), `d = 599` with
  `D = 1020` (252 directions; 27 rounds, 35 439 points, 616 seconds; 710, then 659 vertices) and `d = 959 =
  7 · 137` with `D = 2460` (156 directions; 57 rounds, 18 149 points, 524 seconds; 551, then 513 vertices).
  `263 ≡ 599 ≡ 2² (mod 7)` and `959 ≡ 0 (mod 7)`, so `χ = 4` for all three. Every graph found in the scan
  has a 5-cycle, and so do the three new ones.
- **A figure.** `papers/quadratic-planes/make_figure.py` draws the graph over `ℚ(√11)` for the paper (Figure
  1), and `scripts/make_figures.py` for the front page (Figure 3): 94 points, 214 unit segments, and the
  stored 4-colouring as marker shapes. The point at the origin has 32 neighbours, all on its unit circle.
- **Smaller witnesses for 11 and 23, and spindles (2 October).** Over `ℚ(√23)` the 5-cycle denominator `D = 156`
  (180 directions) gave a graph with no 3-colouring in 11 rounds (18 041 points, 125 seconds), shrunk to 393
  vertices (`min3multi.py`), which replaces the 660-vertex graph. Over `ℚ(√11)` we tried a spindle: if `0` and
  `m` have the same colour in every 3-colouring of `G` and `4|m|² − 1 = t²` with `t ∈ K`, the rotation by `u =
  (t + i)/(t − i)` moves `m` by exactly 1, so `G`, `uG` and the edge `{m, um}` have no 3-colouring (the Moser
  spindle has `|m|² = 3`, `t = √11`). `targets.py` found pairs two steps apart at such distances for `D = 30`
  (`|m|² = (47 ∓ 12√11)/25`), and `growforce.py` (the growth with `0` and `m` required to differ) reported each
  of the two forced in its first round, on the 11 612 points within two steps of `0` or of `m` (about four
  minutes). **Corrected before publishing:** that graph has no 3-colouring by itself (CaDiCaL, 0.1 seconds), so
  nothing was forced; `growforce.py` did not check it. Indeed already the 5 941 points within two steps of `0`
  have none (where the plain growth stopped, in its first round; a scan of all 430 symmetry classes of `m`
  within two steps found every union of two balls without a 3-colouring for that reason). It still gave the new
  graph: shrinking it directly over 400 random orders gave 94 and 95 vertices, while `spin.py` shrank its union
  with the copy rotated by `u` (22 481 points, denominator 750; `m = [−15, 0, 24, −9]`, `t = (8 − 3√11)/5`),
  over 300 orders, to 76 vertices and 172 edges, all in the rotated copy (2 000 orders found the same graph; the
  pair at the other distance gave 84 over 1 500 orders). Rotated back by `ū` they lie in the first graph, with
  `D = 30` (75 of them within two steps of `0`); certified again from scratch (kissat, drat-trim, and cake_lpr
  in the full check of all 21 graphs), they replace the 94-vertex graph, and Figures 1 and 3 now show them (172
  segments; the origin has 26 neighbours). The 82 vertices over `ℚ(√455)` and 598 over `ℚ(√119)` came from the
  same mistake. `growforce.py` now solves the graph again without the pair, and `spin.py` refuses a graph with
  no 3-colouring (unless `PLAIN=1`) and writes its result rotated back when it lies in the copy. Genuinely
  forced pairs came out over `ℚ(√455)` (5 690 points), `ℚ(√119)` (23 084) and `ℚ(√935)` (9 082 and 9 937
  points); their spindles shrank to 139 (1 500 orders), 802, 488 and 521 vertices, above the published 74, 399
  and 257. Over `ℚ(√83)` it failed: no pair two steps apart is at a spindle distance for any of 13 denominators
  (two steps `u₁ + u₂` are exactly when `(15 − s²)(1 + s²)` is a square in `K`, with `u₁ū₂ = (1 − s² + 2is)/(1 +
  s²)`, a curve of genus 1), forcing growth towards the three kinds of targets three steps away stopped with no
  blocked candidate (14 746 to 15 630 points), and unions of a stopped 17 222-point graph with rotated copies
  sharing up to 4 305 points stayed 3-colourable. `pentagons.py` found no unit pentagon over `ℚ(√47)`, `ℚ(√83)`,
  `ℚ(√107)` or `ℚ(√203)` with three consecutive sides in `U_D` for the denominators tried, whatever the other
  two sides; the colourings of the stopped graphs over `ℚ(√83)` show no bias along any direction (between 50 and
  71 % of the edges along a direction step the colour the same way), so they are not periodic in disguise
  either.
- **`χ(ℚ(√11)²) = 4` in Lean (2 October).** `lean/Q11.lean` (now `lean/Sqrt11.lean`, see the next item), written
  from the data by `lean/tools/q11_lean.py`, proves `Q11.chromaticNumber_eq_four` with Mathlib v4.34.1, using only
  `propext`, `Classical.choice` and `Quot.sound`. Lower bound: `checkEdges_E` (the kernel evaluates the two
  integer identities for the 172 edges), `adj_pt` (they give distance 1, since `r11² = 11`), and Mathlib's
  `lrat_proof` on `q11.cnf` with the LRAT proof `q11.lrat` (126 lines, from kissat and `drat-trim -L`), which
  yields a 228-variable propositional theorem; a 3-colouring, its colours renamed so that the fixed edge has
  colours 0 and 1, refutes each of its 594 disjuncts. Upper bound: Moorhouse's reduction at 7 from a valuation
  subring with 7 in its maximal ideal (Chevalley), its residue field `𝔽₇` (one of `±√11 − 2` lies in `𝔪`; Hensel's
  lemma gives integers `bₖ ≡ √11 (mod 7ᵏ⁺¹)`), the integrality of unit vectors (`−1` is not a square mod 7) and
  the stored 4-colouring of `𝔽₇²`. The file compiles in about a minute. Two practical points: with all of Mathlib
  imported, `decide +kernel` on statements with `^` and `Prop`-level membership in lists of tuples ran out of
  memory (6 GB), while the same checks as Boolean recursions with products took 2 seconds; and the names that
  `lrat_proof` gives its auxiliary definitions are private, so the proof uses the propositional theorem itself.
- **Lean for nine fields (2 October).** The `d = 11` proof became a library, `lean/QuadraticPlanes.lean`, and
  one generated file per field, `lean/Sqrt{d}.lean` (named so, since `Q23` is already `ℚ(√2, √3)`), from
  `lean/tools/field_lean.py`. The library proves the three upper bounds the fields use, for every `d`: the
  reduction at 7 when `d ≡ s² (mod 7)` with `7 ∤ s` (Hensel's lemma), the reduction at 7 when `d = 7d′` with
  `7 ∤ d′` (then `√d ∈ 𝔪`, and if `N₀ + N₁√d ∈ 7O` then 7 divides both, which gives the descent), and the
  reduction at 2 when `d ≡ 3 (mod 8)`: with `a = x + y/√d`, `b = 2y/√d` the squared length is
  `a² − ab + κb²`, `κ = (d + 1)/4` odd, and the residue field at 2 is `𝔽₂` because `π = √d − 1` has
  `π² = 2((d + 1)/2 − √d)` and `N₀ + N₁π ∈ 2O` forces both `Nᵢ` even. The fields with a Lean proof are those
  whose LRAT proof is small enough: 11 (13 KB of LRAT; 25 s to compile, 0.5 GB), 455 (11 KB; 33 s), 191 (25 KB;
  31 s), 935 (125 KB; 205 s, 1.1 GB), 251 (86 KB; 261 s, 1.1 GB), 179 (422 KB; 270 s, 2.5 GB), 131 (114 KB;
  365 s, 1.4 GB), 431 (177 KB; 398 s, 1.4 GB) and 119 (330 KB; 616 s, 2.2 GB), on a shared 4-core machine.
  The time grows with the number of clauses (each clause is one goal after `casesm*`) and the memory with the
  LRAT proof. The other fields have LRAT proofs from 0.7 MB (`d = 263`, the best of eight kissat seeds; the
  seeds changed the size by at most 30 %) to 70 MB (`d = 95`), so they stay with drat-trim and cake_lpr.
- **Three more fields: `d = 611, 791, 911` (2 October).** Scan Q8 (`scan_r5.sh`, the variant growth `grow3r.py`
  with radius-2 seeds, 1 500 s per field) tried denominators not used before for the fields still open. It stopped
  with 3-colourable graphs for `83:1020`, `203:1020`, `107:1560`, `83:2040`, `287:1560`, `407:1560`, `287:2040`
  and `491:1020`, and kissat found no 3-colouring for `611:1020` (round 7, 10 580 points, 65 s), `695:1020` (round
  90, 16 158 points), `791:1020` (round 46, 17 750 points) and `911:1560` (round 8, 40 198 points). The
  incremental shrink (`min3inc.py`) gave vertex-critical graphs with 715, 977 and 329 vertices, and random
  deletion orders for 40 minutes (`min3multi.py`: 5, 27 and 60 orders) 712, 898 and 327. `certify_q.py` certified
  each from scratch: exact unit edges and no others, no triangle, kissat UNSATISFIABLE with drat-trim VERIFIED for
  both encodings, a 4-colouring, and a 3-colouring of every vertex-deleted graph; the checker with kissat,
  drat-trim and cake_lpr then confirmed all 24 graphs (`data/quadratic_planes/cake_lpr_checks.txt`). The upper
  bounds are the reduction at 7: `611 ≡ 3²` and `911 ≡ 1² (mod 7)`, and `791 = 7 · 113`. Unlike the six fields of
  the previous scan, these direction sets close no 5-cycle, and the graphs' shortest odd cycles have length 7; so
  a 5-cycle helps but is not needed. For `d = 695` the incremental shrink was too slow (one test took 540 s on a
  9 630-point core), and `min3fast.py` (kissat cores) is still shrinking it. The 327-vertex graph over `ℚ(√911)`
  has a 214 KB LRAT proof (kissat's default seed; the other five seeds gave up to 312 KB), so it got a Lean file
  too, `lean/Sqrt911.lean`: 343 s to build and 120 s to replay with `leanchecker` on the shared machine. The
  graphs over `ℚ(√611)` and `ℚ(√791)` have LRAT proofs of 7.7 and 3.0 MB.
- **Smaller graphs for `d = 455` and `191` (2 October).** 3 000 random deletion orders from the grown graphs
  (`min3multi.py`) had given 74 and 100 vertices again. `min3fast2.py` is `min3fast.py` (rounds of drat-trim cores
  with several kissat seeds, then deletion with tabu search first), but it saves the vertex set after every core
  round, and in the deletion phase it takes the drat-trim core of each refutation as the new vertex set. On the
  grown graph of `d = 455` (2 930 points, 3-core 1 310) the core rounds gave 157, 98, 91, 85, 81 and 78 vertices,
  and its deletion phase 72; on that of `d = 191` (6 684 points, 3-core 1 963), 134, 122 and 120, and 102. Random
  orders started from these cores did better than from the grown graphs, whose first cores of failed assumptions
  have 234 and 438 vertices: for `d = 455` every core of at most 98 vertices gave 71 (from the 78-vertex core, 980
  of 3 000 orders), and for `d = 191` the 122-vertex core gave 96 (394 of 1 000 orders; the 120-vertex core gave
  102). `certify_q.py` certified both from scratch: exact unit edges and no others, no triangle, kissat
  UNSATISFIABLE with drat-trim VERIFIED for both encodings, a 4-colouring, and a 3-colouring of every
  vertex-deleted graph. They replace the published graphs, and the checker with kissat, drat-trim and cake_lpr
  confirmed all 24 graphs again (`cake_lpr_checks.txt`); both still contain 5-cycles. Their Lean files were
  written again from the data: LRAT proofs of 23 and 12 KB (the same for twelve kissat seeds), 69 and 35 s to
  build, 18 s each to replay with `leanchecker`, and the same three axioms. The same method is running on the
  other fields.
- **Fields of every even degree (2 October).** A first idea for something new was a cubic field that needs four
  colours, since a field of odd degree contains no `√d` and no `√3`. Moorhouse's Theorem 7.1 rules it out: a
  field of odd degree has a place above 2 with `e·f` odd, and that place 2-colours its plane. The quadratic
  fields give the even degrees instead. If a real number field `L` contains `√d` for one of the twenty-three `d`
  and has a place with residue field `𝔽₇`, then `χ(L²) = 4`: the graph lies in `L²`, unit vectors are integral
  at the place (`−1` is not a square in `𝔽₇`), and reduction gives `χ(L²) ≤ χ(𝔽₇²) = 4`. For
  `L = ℚ(√11, 7^{1/m})`, 7 splits in `ℚ(√11)` and `x^m − 7` is Eisenstein at each prime above it, so
  `[L : ℚ] = 2m` and those primes are totally ramified in `L`, with residue field `𝔽₇`. So every even degree
  occurs for real number fields with `χ = 4`, and no odd degree does. The note (§5) and the paper (Corollary 4)
  say so.
- **Every graph in Lean, the larger ones given their formula's unsatisfiability (2 October).** Other kissat
  configurations (`--unsat`, `--plain`, `--sat`, seeds, no probing, other tiers) changed the LRAT proofs of the
  other fields by at most about 25 % (`d = 263`: 0.83 to 1.0 MB), far from the 0.4 MB that `lrat_proof` handles in
  minutes. So those fields now have Lean files of another kind. `lean/ColouringFormula.lean` defines the colouring
  formula as a Lean object, `colourCNF E u₀ v₀` (lists of DIMACS literals, in the order of `q{d}.cnf`), and proves
  `not_colorable_of_unsatisfiable`: if no assignment satisfies it, the graph is not 3-colourable. Each of the other
  files proves `chromaticNumber_eq_four_of_unsatisfiable` (for `d = 47`, `not_colorable_three_of_unsatisfiable`)
  with the hypothesis `Unsatisfiable formula`, and checks with `#guard`, when it is built, that `parseDimacs` reads
  exactly `formula` from `q{d}.cnf`. The checker, with `--cake-lpr`, now also has cake_lpr check an LRAT proof of
  the stored file itself (before, only of its own encoding), so the hypothesis is checked by a verified checker.
  Two changes made the files fast. The coordinates are written with their type, `(-1430 : ℤ)`: without it Lean
  took 236 s to elaborate the 394 points of `q263.json`, with it about 2 s. And the points sit in a balanced tree
  (`PtTree`), so that the kernel finds a point in about log₂ n steps instead of n: for `d = 95` (1 404 points,
  3 780 edges) the kernel check of the edges went from 187 s and 10.5 GB to about 60 s and 2 GB. The ten files
  with `lrat_proof` were written again in the same form. The edge lists come in pieces of at most 500, since one
  list of 3 780 pairs exceeded the elaborator's recursion depth. Locally, on the shared four-core machine, all 30
  modules built one at a time in 41 minutes (the conditional files in 36 to 110 s and at most 2.3 GB; `d = 119`,
  the slowest with `lrat_proof`, in 354 s instead of 616 s), `leanchecker` replayed every module in 27 minutes,
  and the 27 theorems depend only on `propext`, `Classical.choice` and `Quot.sound`.
- **A new field: `d = 443` (2 October).** Scan Q14 grows each open field with the denominator that `gatescan.py`
  ranks first: every gate open, and the most directions (`scan_r8.sh`, two copies sharing a list of finished
  fields). For `d = 443` that is `D = 2652` (212 directions), and the variant growth found no 3-colouring at round
  15, with 25 429 points, after 794 s. The shrink worker (`min3inc.py`) gave a vertex-critical graph with 726
  vertices, which `certify_q.py` certified; random deletion orders (`min3multi.py`, 35 orders in 20 minutes) gave 703
  vertices and 1 765 edges, certified again from scratch: exact unit edges and no others, no triangle, kissat
  UNSATISFIABLE with drat-trim VERIFIED for both encodings, a 4-colouring, and a 3-colouring of every
  vertex-deleted graph. The upper bound is the reduction at 7, since `443 ≡ 3² (mod 7)`; `443 ≡ 3 (mod 8)`, so
  Fischer's Theorem 10 gives it too. The directions close no 5-cycle, so the graph has no odd cycle shorter
  than 7. The other fields of the scan so far (`d = 227, 287, 299, 323, 347, 371, 395, 407, 419, 467, 491`)
  reached the 25-minute limit with graphs that were still 3-colourable. A first 40-minute run of random orders
  reached 703 vertices but was stopped by an outer time limit equal to its own, before it wrote its result; the
  run was repeated with a shorter limit of its own.
  The sweep of drat-trim cores and random orders over the other fields (`min3fast2.py`, `min3multi.py`) gave
  smaller graphs for `d = 935` (257 → 252 vertices) and `d = 239` (355 → 339), both certified. `lean/Sqrt443.lean`
  proves the theorem given the unsatisfiability of its formula, like the other large graphs; cake_lpr checked
  all 25 graphs again, each in both encodings.
- **A smaller graph for `d = 239`, and corrections after a referee's reading (2 October).** The random orders
  from the 449-vertex drat-trim core of `d = 239` gave 338 vertices and 840 edges (29 of 729 orders), certified
  from scratch by `certify_q.py`; it replaces the 339-vertex graph. `lean/Sqrt239.lean` was written again from
  the data (built and replayed locally in 45 s and 20 s), and cake_lpr checked all 25 graphs again, each in both
  encodings and on the stored formula. A subagent then read the paper as a referee would, recomputed every
  number from the data (with CaDiCaL as a second solver) and checked the citations it could reach. Corrected:
  - **An error.** The note and the paper gave the 44 vectors `s/s̄` (`s` with coefficients in `{−1, 0, 1}`) over
    `ℚ(√47)` as an example of the gate at 2. Eight of them, `±(23 ± i√47)/24` and their quarter turns, are not
    integral at 2, and `12z + 12z̄ + 23 = 0` for `z = (−23 + i√47)/24` is a closed walk of odd length 47: the
    graphs built from them were bipartite only because they were small (the research log of 25 September drew
    the wrong conclusion). The gates are now stated with the rule they imply: a gate at `p` closes whenever
    `p ∤ D`, so `3 | D`, `2 | D` when `d ≡ 7 (mod 8)` and `5 | D` when `d ≡ 0, ±1 (mod 5)`; every published
    denominator meets it, and the non-trivial example is `d = 83`, `D = 1230`.
  - Four published graphs (`d = 191, 239, 455, 935`), not two, came from random orders started at a drat-trim
    core. The stored DRAT proofs have 1.4 kB to 17 MB (kissat's binary format; 42 MB in text form for
    `d = 95`) and each drat-trim check at most 18 s, not "a few megabytes". The growth ended with up to
    40 198 points (`d = 911`), not 39 265. `χ(𝔽₇²) = 4` is Moorhouse's Table 6.1 (§6), not §7. The citation of
    hn-2adic-obstruction names the file (`RESULTS.md`, §0, item 3; its "Corollary D" is in `NOTES.md`), and
    the reference to Soifer's book, which we have not read, is gone. The paper's abstract now says what is
    proved in Lean (for `d = 47`, the lower bound); its Lean paragraph says that `#guard` compares the formula
    with the stored file by evaluation, not in the kernel; the reduction argument cites Moorhouse's Lemma 4.2
    (every component is a translate of the component of the origin).
  - The intro gives a direct proof of `χ ≥ 3` for `d ≡ 3 (mod 4)` (the referee's remark):
    `((d + 1)/4)(z + z̄) + ((d − 1)/2)·1 = 0` for `z = (1 + i√d)/(1 − i√d)` is a closed walk of odd length `d`.
  - The checker now reports the girth (4 for every graph) and prints the SHA-256 hash of each stored formula,
    and a test checks that the log of the cake_lpr run names the formulas as they are now (before, a stale log
    would have passed).
  The LRAT proofs of the fifteen conditional graphs (kissat seed 0, `drat-trim -L`) have from 1.0 MB
  (`d = 263`; 0.67 MB with the best of eight seeds) to 70 MB (`d = 95`).
- **Moorhouse's `ℚ(√47)`: the 11-adic plane (2 October).** The upper bound 5 is the reduction at a prime above
  11, where `ℚ(√47)` embeds in `ℚ₁₁` (and so does `ℚ(√3, √5)`, Voronov's case, whose bound 5 has the same
  source). Every finite level `G_k = Cay((ℤ/11^k)², T_k)` of the 11-adic plane bounds `χ`, and `χ(G_k)` does not
  increase with `k`, so a 4-colouring of some `G_k` would give `χ(ℚ(√47)²) = χ(ℚ(√3, √5)²) = 4`. `G₁` and `G₂`
  have none. At level 3 (1 771 561 points, 1 452 unit vectors) we looked for colourings constant on the orbits of
  a group of automorphisms that fixes no edge (`data/quadratic_planes/scripts/level3.py`):
  - the rotations `t ≡ 1 (mod 11)`: 15 961 orbits, 9 864 756 edges, kissat UNSAT (a unit triangle pinned);
  - the rotations `t ≡ 1 (mod 121)` and the translations by `121·(ℤ/11)·(1, 0)`: 27 951 orbits, 2 576 816
    edges, UNSAT.
  The same construction at level 2 is UNSAT, as it must be. A 4-colouring of `ℚ(√47)²` would therefore have to
  be finer than these 11-adic ones. We also tried splitting the edges by the 2-adic place, which splits in
  `ℚ(√47, i)`: the edge vectors integral there give a bipartite graph (the gate at 2), so if the others did too, a
  product of two 2-colourings would 4-colour the plane. In the 816-vertex graph 451 of the 2 134 edges are
  integral at 2 and the other 1 683 contain an odd cycle, so this fails. In the other direction `χ = 5` would
  need a triangle-free 5-chromatic unit-distance graph in the plane, itself an open problem; a growth at four
  colours over `ℚ(√47)` (`grow4r.py`, `D = 240`, from the points within two steps of `0`) reached 12 799 points
  and 46 599 edges in 212 rounds, 4-colourable throughout and with about two blocked candidates per round, and
  was stopped.
- **The other places of `ℚ(√47)` (2 October).** A colouring by reduction at a place `v` is locally constant on
  `K_v²`. Where `−1` is a square in `K_v` (the places above 2, 3, 5, 7, 13, 17, …) there is no such colouring with
  finitely many colours: in the coordinates `z = x + iy`, `w = x − iy` the unit steps are
  `(z, w) ↦ (z + t, w + 1/t)`, and if `c` is constant on a ball of radius `r` around `(z₂, w)`, then for
  `|z₂ − z₁| > 1/r` the point `(z₁, w)` is adjacent to `(z₂, w + 1/(z₂ − z₁))`, which has the colour of `(z₂, w)`.
  So on each line `w = const` every colour class is bounded, and finitely many bounded sets do not cover `K_v`
  (Bardestani and Mallahi-Karai show more: the hyperbola graph of `ℚ_p` has infinite Borel chromatic number).
  The other places lie above the primes `p ≡ 3 (mod 4)` with `(47/p) = 1` (11, 19, 23, 31, 43, 67, 107, …) and
  above 47, which ramifies. At a place above such a `p` the colouring factors through some level
  `G_k = Cay((ℤ/p^k)², T_k)`, and Hoffman's bound settles every level at once when `p ≥ 23`:
  - the eigenvalues of `G_k` are the sums `Σ_{t ∈ T_k} e(⟨ξ, t⟩/p^k)`. For `ξ` of level 1 they are `p^{k−1}`
    times those of `G₁`, which are Kloosterman sums of absolute value at most `2√p` (Medrano, Myers, Stark and
    Terras). For `ξ` of exact level `ℓ ≥ 2`, write the rotations as `t₀(1 + i p^m s)` with `m = ⌈ℓ/2⌉` and sum
    over `s` first: only the `t₀` with `ξ̄ t₀` real modulo `p^{ℓ−m}` survive, so the sum is 0 when `|ξ|²` is not
    a square modulo `p` and at most `2p^m` in any case, at most `2/(p + 1)` of the degree `(p + 1)p^{ℓ−1}`;
  - so the smallest eigenvalue, as a fraction `μ` of the degree, is that of level 1 at every level, and Hoffman's
    ratio `−μ/(1 − μ)` bounds the independence ratio of every `G_k`. It is 0.2855 for `p = 11`, 0.2756 for 19,
    0.24908 for 23, 0.249997 for 31, 0.2138 for 43 and 0.1813 for 67, and below `1/4` for every `p ≥ 37` by
    the bound `2√p`. Below `1/4` no level has a proper 4-colouring. Among the primes `p ≡ 3 (mod 4)` below 700
    only 3, 7, 11 and 19 have a ratio of at least `1/4` (`hoffman_padic.py`; `spectrum.py` computed every level
    up to 4 for `p = 11`, 3 for 19 and 2 for 23, 31, 43 and 67; at level 2 the largest new eigenvalue
    comes within 0.1% of `2/(p + 1)`).
  - The same argument works at the ramified place above 47: there `O[i]` is unramified over `O`, the
    uniformiser `π = √47` lies in `O`, and the levels are `(O/π^k)²`, so the new eigenvalues are again at most
    `2/(q + 1)` of the degree, with `q = 47`. The level-1 plane is `𝔽₄₇²` (ratio 0.2111), so every level is
    excluded. (At level 2, `O/π² ≅ 𝔽₄₇[ε]` with `ε² = 0`, this is visible directly: a unit vector is `u₀ + εu₁`
    with `u₁ ⊥ u₀`, and summing over `u₁` leaves at most two `u₀`.)

  So reduction at one place can give `χ(ℚ(√47)²) = 4` only through the 11-adic plane at level 3 or higher or
  the 19-adic plane at level 2 or higher. Several places at once do not
  obviously help: such a colouring colours the tensor product of the levels, whose fractional chromatic number
  is the smallest of theirs (Zhu), and that is above 4 at every place with Hoffman ratio below `1/4`. On the two
  open places:
  - at 19, level 1 needs five colours (`notes/local_colourings.md` §13). Level 2 (130 321 points, 380 unit
    vectors) has no 4-colouring constant on the orbits of the rotations `t ≡ 1 (mod 19)`: 7 201 orbits and
    1 245 070 edges, kissat UNSAT within a minute, with an edge pinned (`√3 ∉ ℚ₁₉`, so there is no triangle;
    `levelp.py`), nor one invariant under the translations by `19·(1, 0)` (6 859 classes, 1 179 748 edges,
    UNSAT; `levelt.py`). The whole of level 2 (24 760 990 edges, 99 million clauses) is with kissat;
  - at 11, `α(G₁) = 28` (CP-SAT), a ratio of 0.231, and among the rotation-invariant independent sets of `G₂`
    CP-SAT found none larger than the lifts of level 1 (`28 · 121 = 3 388`) in 900 seconds (bound 4 651).
- **The 11-adic plane at level 3 needs five colours (2 October).** A proper 4-colouring of a level restricts to the
  preimage of any set of points of the level below, so a set with no proper 4-colouring at one level gives a
  smaller search at the next: refute its preimage (`p²` points above each point). `liftcore.py` does this with
  kissat, has drat-trim check the proof, and shrinks to the drat-trim core (the points whose "some colour" clause
  the proof uses), which again has no proper 4-colouring; `crit4.py` then makes the set vertex-critical with one
  incremental CaDiCaL solver.
  - Level 1: the drat-trim cores of `𝔽₁₁²` end at 69 points (287 edges) with no proper 4-colouring.
  - Level 2: their preimage (8 349 points, 381 997 edges) has none (kissat about 15 minutes), and its cores end
    at 364 points; `crit4.py` makes that 244 points and 1 269 edges, vertex-critical.
  - Level 3: the preimage of the 364 points (44 044 points, 3 584 383 edges of `G₃`, whose 1 452 unit vectors are
    the circle modulo 1 331) has no proper 4-colouring: kissat UNSAT and drat-trim VERIFIED within four minutes. So
    does the preimage of the 244 points (29 524 points, 1 689 039 edges; nine minutes).
  - `check_lift.py`, written separately (the unit vectors by a direct search, the points listed one by one, the
    colour-major encoding, another pinned triangle), agrees on both counts and both answers, and its logs are in
    `data/quadratic_planes/padic11.logs/`. The 69 and 244 points are in `data/quadratic_planes/padic11.json`, and a
    test refutes both levels again with CaDiCaL in under a second.

  So `Cay((ℤ/1331)², T₃)` has no proper 4-colouring. This says nothing yet about level 4: each level maps onto
  the one below, so colourings pass up the levels and obstructions do not. A 4-colouring of `ℚ(√47)²` or of
  `ℚ(√3, √5)²` by reduction above 11 would need level 4 or more. Lifting again
  needs a smaller level-3 set: the cores of the 44 044 points reached 15 876 points, and `crit4.py` was shrinking
  them further when this was written. At 19 the same method has no small start: the drat-trim core of `𝔽₁₉²` is
  all 361 points, so its preimage is the whole of level 2 (130 321 points), where kissat stopped after 90
  minutes without an answer; subsets with 19 random points in each fibre were also undecided within 10 minutes.
- **`ℚ(√491)`: a twenty-fifth field (2 October).** The Q15 scan (`scan_r8.sh`, each field with a gate-open
  denominator rich in directions) found at 15:16 UTC a graph over `ℚ(√491)` with no 3-colouring: `D = 2340`
  (180 directions, no 5-cycle among them), 27 rounds of `grow3r.py`, 22 135 points and 60 670 edges. The shrink
  worker (`min3inc.py`, one incremental CaDiCaL solver) made it vertex-critical in four minutes: 835 vertices,
  2 023 edges, degrees 3 to 91, 154 of the 180 directions used, shortest odd cycle 7. `certify_q.py` certified it
  from scratch (exact edges and no other unit pairs, no triangle, kissat UNSAT and drat-trim VERIFIED for both
  encodings, a proper 4-colouring, and a 3-colouring of every vertex-deleted graph). Since `491 ≡ 1 (mod 7)`,
  Moorhouse's reduction at 7 gives `χ ≤ 4`, so `χ(ℚ(√491)²) = 4`. Its Lean file is conditional on the
  unsatisfiability of `q491.cnf`, like the other large graphs, and the run with cake_lpr was repeated for all
  twenty-six graphs. Writing the field lists we noticed that the note's list of the `d` that are nonzero squares
  modulo 7 had missed 443 (added with this field; the paper's list had it).
- **`ℚ(√851)`: a twenty-sixth field (2 October).** In the Q14 scan the field had stayed 3-colourable (with
  `D = 2550`, 268 directions, the growth stopped at 4 104 points with no blocked candidate), and in Q15 `D = 1530`
  (164 directions) went 80 rounds to 16 640 points while adding only a few points per round. With `D = 2460`
  (132 directions) the Q15 scan found at 18:06 UTC a graph with no 3-colouring: 11 rounds of `grow3r.py`,
  10 992 points and 27 911 edges. `min3inc.py` made it vertex-critical in 94 seconds: 538 vertices, 1 368 edges,
  degrees 3 to 63, 98 of the 132 directions used, shortest odd cycle 7. `certify_q.py` certified it from scratch
  (exact edges and no other unit pairs, no triangle, kissat UNSAT and drat-trim VERIFIED for both encodings, a
  proper 4-colouring, and a 3-colouring of every vertex-deleted graph). Since `851 = 23 · 37 ≡ 2² (mod 7)`,
  Moorhouse's reduction at 7 gives `χ ≤ 4`, so `χ(ℚ(√851)²) = 4`. Its Lean file is conditional on the
  unsatisfiability of `q851.cnf`, like the other large graphs, and the run with cake_lpr was repeated for all
  twenty-seven graphs.
- **Planes over `ℚ_p` (2 October).** The two halves of the argument above also work over the complete fields
  `ℚ_p`. Bardestani and Mallahi-Karai proved that the Borel chromatic number of `ℚ_p²` (for `x² + y²`) is finite
  exactly when the form is anisotropic, but we found no exact value in the literature. For `p = 2` and
  `p ≡ 3 (mod 4)` unit vectors are integral, so a colouring of `𝔽_p²` colours `ℚ_p²` coset by coset; and every
  certified graph over `ℚ(√d)` with `d` a square mod `p` is a subgraph of `ℚ_p²`. This gives `χ(ℚ₂²) = 2`,
  `χ(ℚ₃²) = 3` (a 5-cycle over `ℚ(√7)`, checked exactly), `χ(ℚ₇²) = 4` (the 76-vertex graph over `ℚ(√11)`, since
  `11 ≡ 2² mod 7`), `4 ≤ χ(ℚ_p²) ≤ 5` for `p = 11, 19`, `χ(ℚ_p²) ≥ 4` for all `p ≡ 3 (mod 4)` from 7 to 79, and
  `χ(ℚ₈₃²) ≥ 5` from the 803-vertex graph over `ℚ(√3, √11, √247)` (`padic_planes.py`; note §5). The same values
  hold for Borel colourings. `ℚ₁₁` contains both `ℚ(√47)` and Voronov's `ℚ(√3, √5)`, so one number, `χ(ℚ₁₁²)`,
  sits above both open questions: if it is 4, both fields have `χ ≤ 4`; a 5-chromatic graph over any number field
  inside `ℚ₁₁` makes it 5. The three exact values are also proved in Lean (`lean/PadicPlanes.lean`, written by a
  separate agent and checked here again: built from scratch, replayed by `leanchecker`, axioms
  `[propext, Classical.choice, Quot.sound]`). The upper bound at 7 is `QuadraticPlanes.sumSqGraph_colorable` for
  the valuation subring `ℤ_[7]`; the lower bound sends the graph of `Sqrt11.lean` into `ℚ_[7]²` through a square
  root of 11 from Mathlib's Hensel's lemma, and holds in any field of characteristic 0 containing one.
- **Measurable colourings of `ℚ_p²` (2 October).** Asked for a theorem nobody had stated, we turned the eigenvalue
  bounds of §6 into one about measurable colourings: for `p ≡ 3 (mod 4)` a measurable colouring of `ℚ_p²` has a
  class of measure at least `1/k` in the compact group `ℤ_p²`, and the Delsarte–Hoffman argument on that group
  bounds it by `−m/(1 − m)`, `m` the least Fourier coefficient of the circle measure: the least eigenvalue of
  `𝔽_p²` over its degree at level 1, and at most `2/(p + 1)` at deeper levels. So `χ_m(ℚ_p²) ≥ 1 + (p + 1)/(2√p)`
  (Weil), which is unbounded, and from the exact spectra in interval arithmetic (`padic_measurable.py`, 120 bits):
  at least 5 colours for `p = 23, 31, 43, 47` (4.000044 for `p = 31`), 6 for `p = 59` and every `p ≥ 67`, 7 for
  `p = 71` and every `p ≥ 103`, 8 for every `p ≥ 131`, 9 for `p = 191` and every `p ≥ 199`. In the real plane
  six measurable colours is open. A side computation: tabu search finds 8-colourings of `𝔽₂₃²` at once but no
  7-colouring in 120 million steps, and kissat with 5 colours gave no answer in 30 minutes; whether the table's
  `5–8` for `q = 23` is really 8 is being tested with kissat (a triangle pinned, 7 and then 6 colours).
- **`ℚ(√83)` again (2 October).** With `D = 2958` (324 directions, the most of any gate-open denominator up to
  3 000) the growth stopped at 2 788 points with no blocked candidate. Two explanations are ruled out: no proper
  3-colouring of `Cay(M/mM, U)` exists for `m ≤ 13` (`periodicq.py`), so there is no periodic colouring with a
  small period; and there is no colouring `c(P) = ⌊3{t·P/2997}⌋` with `t ∈ ℤ⁴` (CP-SAT: infeasible), so none
  by a character of that resolution. The shortest odd cycles have length 7 for `D = 2958` and `1530`, and 9 for
  `D = 2040` (`oddmitm.py`).

- **The `p`-adic Hadwiger–Nelson problem (2 October, evening).** Rereading Bardestani and Mallahi-Karai
  (arXiv 1507.05300, §1): their Question 1 asks whether the Borel chromatic number of `ℚ_p²` is bounded by a
  constant independent of `p ≡ 3 (mod 4)`. The measurable bound above answers it: no, since
  `χ_Bor ≥ χ_m ≥ 1 + (p + 1)/(2√p)`. The coset colouring gives `χ_Bor(ℚ_p²) ≤ χ(𝔽_p²) ≤ p + 1` (Brooks; Vinh's `(p + 1)/2` is better, see below), where
  they had `O(p²)`. We looked for a later answer (their 2017 paper on polynomial configurations, arXiv
  1701.06024; Davies 2023; web searches) and found none. Davies (arXiv 2308.16885, Theorem 3, from a theorem of
  Graham) proved that every finite colouring of `ℚ²` has a monochromatic pair with
  `(x − x′)² − (y − y′)² = 1`; through `(x, y) ↦ (x, iy)` this gives `χ(ℚ_p²) = ∞` for `p ≡ 1 (mod 4)`, a
  one-line consequence we have not seen stated. So `χ(ℚ_p²)` is finite exactly for `p = 2` and `p ≡ 3 (mod 4)`.
  Last, a remark with Chebotarev's theorem: no finite set of number fields with 4-chromatic graphs gives `χ(ℚ_p²) ≥ 4` for every
  `p ≡ 3 (mod 4)`, because a prime whose Frobenius copies the one at 3 only sees fields with a place of residue
  field `𝔽₃`, and those are 3-colourable (note §5). For our 27 fields the first prime that escapes is
  `2 129 503 819` (`padic_reach.c`, a sieve with Jacobi symbols, 21 s; `padic_reach.py` checks it by Miller–Rabin
  and Euler's criterion, and every prime below `10⁷` again), so `χ(ℚ_p²) ≥ 4` for every prime `p ≡ 3 (mod 4)`
  from 7 below it, where the table had stopped at 79. The proofs are short and use known tools
  (Delsarte–Hoffman, Weil, Chebotarev); nobody outside the project has checked them. They are written up as a
  draft, *Colouring the p-adic plane* (`papers/padic-planes/`), with a self-contained proof that the
  level-1 Fourier coefficients are minus Kloosterman sums, `λ = −K((a² + b²)/4)` (checked numerically for
  `p ≤ 31`).
- **A referee's reading of the p-adic draft, and a correction (2 October, night).** A separate agent refereed
  `papers/padic-planes/` against the sources and recomputed every number (the Kloosterman identity for
  `p ≤ 59`, Table 1, the Weil thresholds, the exact spectra up to 200, the 5-cycle, the sieve to `2.2·10⁹` with
  its own Legendre symbols, all 27 graphs, `five_247_c.json`, the 11-adic obstruction sets). It found no
  mathematical error; Theorem 1 and the negative answer to Question 1 stand. It corrected the attributions:
  Madore (arXiv 1509.07023, ¶1.5, Remark 3.6, Propositions 3.2, 3.8 and 4.3) had already stated
  `χ(ℚ_p²) ≤ χ(𝔽_p²)` for `p ≡ 3 (mod 4)`, the reduction giving `χ(ℚ₂²) ≤ 2`, and a 9-cycle over `ℚ(√7) ⊂ ℚ₃`,
  so `χ(ℚ₂²) = 2` and `χ(ℚ₃²) = 3` follow from his paper: **our earlier claim that the three values were the
  first exact values known was wrong**; the new value is `χ(ℚ₇²) = 4` (the plane `ℚ₇²` has no unit triangle, as
  3 is not a square mod 7, so a triangle-free graph such as the one over `ℚ(√11)` is needed). Lemma 8 is the ratio
  bound of Bachoc–DeCorte–Oliveira–Vallentin (stated on `ℚ_p^n` in BMK's Theorem 2.5), the Kloosterman eigenvalues
  are due to Medrano–Myers–Stark–Terras, and Vinh's Theorem 1 gives `χ(𝔽_p²) ≤ (p + 1)/2`. We read BMK's other
  paper, arXiv 1511.02427 (non-singular and hyperbola graphs over finite rings): it does not treat Question 1.
  Other fixes: Proposition 5 is about finitely many number fields, not about finitely many abstract graphs;
  "first such prime" is "first such prime after 3"; and Davies's theorem with BMK's Lemma 2.7 gives the general
  statement that the graph of every isotropic form over a field of characteristic 0 has infinite chromatic
  number, so BMK's dichotomy holds for ordinary colourings too. The referee also asked for evidence that
  `χ(𝔽₁₉²) = 5`: `finite_planes.json` now stores a 5-colouring of `𝔽₁₉²`, and `finite19.logs/` the formula with
  one edge fixed, kissat UNSAT (8 s) and drat-trim VERIFIED (5.5 s); a new test refutes it again with CaDiCaL.
- **The search over `ℚ(√47)` at 70 000 points (2 October, night).** Three of the four four-colour forced-pair growths
  with `D = 240` stopped at a one-hour kissat time-out: `b240` at round 9 (72 997 points, 371 369 edges) and, on the
  cloud machine of share A, `a12` (72 179 points) and `a13` (76 482 points); `a11` went on (77 490 points, its last
  colouring took 35 minutes). The formulas were rebuilt from the saved states (`mkcnf_state.py`, the same
  encoding as `growforce4.py`) and are being decided with longer runs: kissat for 8 hours here, a portfolio of
  four solvers on `b240` (share C) and kissat in its `--sat` and `--unsat` modes on `a12` and `a13` (share D), up
  to 20 hours each. The growths become slow at this size whether or not a forced pair is near, so a time-out is
  no evidence either way; an UNSATISFIABLE answer would have to be shrunk to a small forcing core, spun, and
  certified with drat-trim before it means anything. The `s4080` growth (`D = 4080`) was stopped by the kernel's
  memory limit at round 11 (77 800 points, 10 GB, 63 million candidate points), and the scans Q15a/Q15b finished at
  22:01 UTC with no new field beyond 491 and 851. Whether `𝔽₂₃²` has a 7-colouring (a triangle pinned) was left
  undecided by kissat after two hours.
- **Lines and higher dimensions, and a second reading (2 October, night).** The draft has a new section: `χ(ℚ_p^n)`
  is finite exactly when `n = 1`, or `n = 2` and `p ≢ 1 (mod 4)`, or `p = 2` and `n ≤ 4`; `χ(ℚ₂³) = 2` and
  `χ(ℚ₂⁴) = 4`, the upper bound by colouring the cosets of the 2-adic Hurwitz order through its residue field `𝔽₄`;
  and `χ(ℚ_p¹) = 2` but `χ_B(ℚ_p¹) = 3` for odd `p`. A second referee, again a separate agent, found the section
  correct, with one gap: the closing remark (no non-degenerate quadratic graph over a local field of
  characteristic 0 has `χ` finite and `χ_B` infinite) rested on a corollary stated for two or more variables, and
  the one-variable case needed its own line. That line, a citation to Serre for forms in five variables, the
  pinned references to Voight's book (Proposition 13.3.4 and Theorem 13.3.11, read in the open-access edition)
  and Madore's ¶1.6 for Benda and Perles (read in his paper) are in.
- **How many primes escape the 27 fields (2 October, night).** `padic_reach.c` run to `3·10¹⁰` finds 17 primes
  `p ≡ 3 (mod 4)` at which no `d` is a nonzero square: 3, `2 129 503 819`, `3 502 762 979`, `3 625 331 999`, …,
  `29 059 558 867` (six minutes; `padic_reach.py` checks all 17 again by Euler's criterion and Miller–Rabin). Chebotarev's
  theorem predicts about 19.4: the 27 values of `d` span a subgroup of rank 25 of `ℚ^×/ℚ^×²` (relations
  `11·35·119·935 = 6545²` and `35·47·455·611 = 21385²`, four factors each), so these primes have density `2⁻²⁵` among
  the primes `≡ 3 (mod 4)`. A first run, asked for four primes, stopped at the fourth and still printed its limit
  `3·10¹⁰`; for a moment we took that for "only three primes below `3·10¹⁰`" (said in conversation, never written
  here), and the full run above replaced it.
- **`ℚ(√47)`: the hard formula `b240` is satisfiable, and the 19-adic plane at level 2 (2 October, night).** Share C
  decided `b240_r9` SATISFIABLE in 36 minutes (kissat 4.0.4 with `--seed=7`, one of four solvers; the default seed had
  run here for over an hour without an answer). Its model, checked here against the graph (72 997 points, 371 369
  edges, no monochromatic edge, `c(0) ≠ c(m)`), restarted the growth at round 10. The first share D never started its
  solvers (its session ended its turn first); a new session, D2, runs kissat with seeds 3 and 7 on `a12` and `a13`,
  and decided `a12` SATISFIABLE in eight minutes (seed 3). Share A's three runs had all ended at kissat time-outs
  (`a11` at 80 490 points); a new session, A2, resumes `a12` from D2's colouring (checked here: 363 419 edges, none
  monochromatic), decides `a11`'s formula before resuming it, and starts a fresh seed. So far every hard formula of
  these growths has been satisfiable once a solver with another seed was given time: the time-outs mark solver
  difficulty, not forcing.
  The other way to settle the question is a 4-colouring of `ℚ₁₉²` that factors through level 2, that is, of
  `Cay((ℤ/361)², U₂)`: it would colour `ℚ(√47)²` with four colours, since `47 ≡ 3² (mod 19)`. No such colouring is
  invariant under the rotations `t ≡ 1 (mod 19)`, under the translations by `19·(1, 0)`, or under those by
  `19·(1, 1)` (the two classes of directions, by norm residue; kissat UNSAT each time, the last also drat-trim
  VERIFIED). The full formula (795 644 variables, 5 617 523 clauses, the line encoding of `liftline.py`) runs here
  and on share E (four more solvers); share E's `verify_model.py` checks any model against the definition of the
  graph. For calibration, tabu search finds no 4-colouring of `𝔽₁₉²` with fewer than 114 monochromatic edges (three
  seeds), while it 5-colours it at once.

- **A local–global question, and two colours for every number field (3 October).** Every upper bound for `χ(F²)`
  that we know comes from a locally constant colouring at one place. `notes/local_global.md` asks whether that is all:
  is `χ(F²)` the least of the local values `χ_loc(v)` (`∞` where `x² + y²` is isotropic, the least chromatic number of a
  finite level where it is anisotropic, `χ_B(ℝ²)` at a real place)? Moorhouse's draft (2010) remarks that several
  places at once cannot beat one place without a counterexample to Hedetniemi's conjecture (his §9) and suspects
  `χ(ℝ²) = 7`, but we found no statement of the question itself.
  - **Two colours, proved.** For every number field `F`, `χ(F²) = 2` iff some prime of `F` above 2 ramifies in `F(i)`.
    The unit vectors form a group, so their additive span `A` is a ring, and a 2-colouring is a ring homomorphism
    `A → 𝔽₂`; Chevalley's extension theorem puts its kernel at a place `w | 2`, and weak approximation on the circle
    rules out the split and the inert places. The "if" half was already the corollary of Proposition A in
    `notes/local_colourings.md` (Madore's Proposition 3.9 is `ℚ(√2)`); the converse is new as far as we know. This
    contains Fischer's Theorem 8 and Moorhouse's Theorem 7.1 (odd degree); `two_colour_criterion.gp` (PARI/GP) agrees
    on 242 quadratic, nine odd-degree and 1 522 biquadratic fields, and `odd_walks.gp` finds exact odd closed walks in
    three quartic fields where no quadratic subfield explains them.
  - **Three colours.** For `ℚ(√d)` the fields with no local 3-colouring are exactly `d ≡ 11 (mod 12)` (above 2 the
    plane is isotropic or contains the graph of `ℚ(√11)`; levels 1 to 3 of the ramified `ℚ₇(√7)`, which occurs for
    `d = 203`, have no 3-colouring, `ramified_levels.py`). `χ ≥ 4` is proved for 27 of them and open for 83, 107,
    143, 167 and 203.
  - **Four colours, a prediction.** A real field with `√3 ∉ F` whose places above 2, 3, 7, 11 and 19 all contain `i`
    has no local 4-colouring and no unit triangle. So the four-colour case of the question would give a triangle-free
    5-chromatic unit-distance graph in the plane, which is open (Soifer 2024; de Grey has one in `ℝ³`). The first such
    quadratic fields are `ℚ(√d)` for `d = 167, 887, 1055, 1319, 1823`, and biquadratic ones include `ℚ(√2, √31)`,
    `ℚ(√2, √47)` and `ℚ(√11, √13)` (`admissible.py`). With the real place, the question also predicts
    `χ(ℝ²) = χ_B(ℝ²)`.
  - **`ℚ(√167)` in practice.** Its unit vectors have large denominators. The three-colour growth with the gate-open
    denominators 2784 and 3480 (172 and 276 directions) was 3-colourable at 17 000 and 41 000 points after eight
    minutes. At four colours, with the pair `0, m` at distance `1/2` (a half-turn spindles it; 16 such `m` lie four
    steps from 0 for `D = 2784` and `D = 4176`), `growforce4.py` stalled at 34 358 points with average degree 4.5,
    against 10 for `ℚ(√47)` at `D = 240`. `χ(H₂₅) ≥ 5` (`hyperbola_plane.py`), so the places above 5 are no gate at
    four colours.
  - **Referee.** A separate agent refereed `notes/local_global.md`: Theorem A is true as stated, for every number
    field, and it found odd walks in twelve quartic fields (eight with Galois group `S₄`). It asked for small fixes,
    all applied: why `φ(u) = 1` (`u` is a unit of `A`); Zorn's lemma and `V ⊇ O_L` in the Chevalley step; the
    attribution of the "if" half to our Proposition A; levels `O_w/𝔪_w^r` at 2-adic places; Hedetniemi
    (Shitov 2019; El-Zahar–Sauer 1985 for three colours); "the first real quadratic field with no local
    4-colouring" was an overclaim (for `d = 47` and `143` the places above 11 are undecided), now "the first
    admissible field"; the thin Hoffman margin at 31 (0.2499973); the real-place clause marked as the speculative
    part (the smallest `d` in the `χ_B(ℝ²)` argument is 635 087); and citations limited to what we read (Soifer's
    chapter 55 through its abstract, de Grey's `ℝ³` graph through MathWorld). Benda–Perles and Johnson's 2000
    survey are still unread.
  - **A restart.** The machine restarted at 23:57 UTC and stopped every local run. The local kissat run on the 19-adic
    level 2 (3 h 45 min) was lost; share E's four solvers continue. The 695 shrink resumed from its 4 393-point core.

- **A short paper on two colours (3 October).** `papers/two-colour-planes/` (5 pages, `amsart`) states and proves
  Theorem A for every number field (Theorem 1), with Corollary 5 for multiquadratic fields (`F²` is 2-colourable
  exactly when every quadratic subfield's plane is; for `G` the square classes generated, no prime above 2 ramifies
  in `F(i)` exactly when `G` contains `−1` or `−5`), the odd-degree case, the same statement for every
  nondegenerate binary form `x² + c y²` with `F(√−c)`, the quartic examples of `odd_walks.gp`, and the
  local–global question as its last section.
  - **Credit corrected before publication.** The first draft credited the "if" direction to Madore and to our
    Proposition A. A referee found that Madore's Propositions 3.2 and 3.8 do not reach ramified places above 2.
    Checking the sources again, we found that the general statement, with the same proof, is Theorem A′ of
    hn-2adic-obstruction (July 2026), whose Corollary B is also the 2-colourable half of Corollary 5. We had
    cited that repository for the 4-colour bounds since 28 September, but not here. We also found that Lemma 2 (a
    2-colouring is a ring homomorphism) is Fischer's Theorem 1(iii) (1990), which he used for quadratic fields in
    his Theorem 8. The draft now says so. What is ours is the converse for every number field (Proposition 4: Chevalley's
    theorem and the density of the circle in its completions), Remark 6 and Section 4.
  - **Section 4 by restriction.** A place `v` above `p` has `F_v ⊇ ℚ_p`, so `χ_loc(v) ≥ χ_M(ℚ_p²)` for every number
    field. This replaces an eigenvalue argument at ramified places, and the admissibility statement now holds for
    every number field. The three-colour claim (a place with `χ_loc ≤ 3` exactly when `d ≢ 11 (mod 12)`) is
    argued in full: `√11` lies in `ℚ₂(√3)` and in `ℚ₇`. The real-place example improves to `d = 186 023`,
    because `χ_M(ℚ₇₁²) ≥ 7`.
  - **Third referee pass.** A separate agent refereed the revised draft against the local copies of the sources and
    found no mathematical error. Its small fixes are applied: the credit in Corollary 5 and in the abstract is for
    real fields; Moorhouse's Theorem 8.6 covers `ℚ(√p)` with `p` prime; Fischer's odd cycle uses his Theorem 7;
    Fischer's Example 4 had singled out `ℚ(√167)` (no additive `k`-colouring for `k < 11`); de Bruijn–Erdős is cited;
    and Soifer's and de Grey's statements are marked as known through the chapter abstract and MathWorld.
  - **Disk full (02:07 UTC).** The proof file of the local `α(𝔽₁₉²) ≤ 90` run reached 4 GB and, with a 2 GB file left
    from the run cut at 23:57, filled the session's disk. That run, the `ℚ(√167)` forced-pair run (its state file was
    truncated) and the 695 shrink stopped. The two proof files were deleted; the 695 shrink resumed from its last
    intact core (4 253 points) and the `ℚ(√167)` run restarted from scratch. No result was affected.

- **A signature of the place above 19 in the solvers' colourings (3 October, 03:00 UTC).** *Retracted at 03:40 UTC:
  see the next item.* The SAT solvers'
  4-colourings of the large growth graphs over `ℚ(√47)` lean towards being locally constant at 19.
  `padic_signature.py` groups the points by their residue modulo `p^r` at a place above `p` and counts how often
  two points in one class have the same colour (1 for a colouring that factors through the level; the sum of the
  squared colour frequencies, 0.25 here, for one unrelated to the place).
  - `b240` (74 497 points): at 19, levels 1/2/3 give 0.26 / 0.40–0.41 / 0.48–0.51 (the two places above 19); at
    11, 0.26 / 0.27 / 0.21–0.23; at 23, 0.26 / 0.24–0.25 / 0.26–0.28; at 17, 31 and 43 the level-2 values are
    0.24 to 0.31.
  - Share F's `a13` (76 482 points, another solver seed, another growth): at 19, 0.26 / 0.42–0.43 / 0.48–0.52; at
    11 and 23, as above.
  - Level 2 has about 95 000 pairs per place, level 3 about 130 (error about 0.04).
  This is what `notes/local_global.md` predicts if a 4-colouring of `ℚ(√47)²` comes from the place above 19:
  level 1 there needs five colours, the 11-adic levels 1 to 3 need five, and every other place contains `i` or
  has `χ_loc ≥ 5`. It is evidence, not a proof.
  - A tabu search for a 4-colouring of the 19-adic level 2 (`level_tabu.c`, 130 321 vertices, neighbours computed
    from the 380 unit vectors) fell within a minute, from a random start and from a start seeded with the `b240`
    colours, to 781 926 = 114 · 6 859 monochromatic edges and stayed there: the lift of the best 4-colouring of
    level 1 (114 bad edges), constant on the fibres. The solvers' colourings over `ℚ(√47)` are not of that kind
    (their level-1 agreement is 0.26), so local search of this sort cannot reach them; the full formula stays with
    share E's solvers.

- **Retracted: the 19-adic signature was an artifact of the directions (3 October, 03:40 UTC).** Split by distance
  in the graph, the same-class pairs at 19 (level 2, one place) agree 0.537 at distance 2 (30 662 pairs), 0.459 at
  distance 4 (33 990) and 0.232 at distance 5 or more (31 584); at 11, 0.530 at distance 2 (11 574), 0.065 at
  distance 3 (3 996), 0.442 at distance 4 (18 185) and 0.242 beyond (167 045). Colours agree more at even distance
  in any colouring. The 108 directions of `D = 240` fall into only 60 classes modulo `19²`, with 128 ordered pairs
  `u + u′ ≡ 0 (mod 19²)`, `u′ ≠ −u`; modulo `23²` and `31²` all 108 are distinct. So at 19 more same-class pairs
  are close in the graph, and nothing is left at long range: the colourings do not lean towards the place above
  19. `padic_signature.py` now has `--by-distance`, and the note (§5) says so.
  - **The method, split by distance, does detect a real local colouring.** Control over `ℚ(√7)`: a three-colour
    growth (`D = 520`) stalls at 2 652 points, that is, its last 3-colouring extends to every candidate point; the
    plane has a 3-colouring at each place above 3. At one place above 3, level 1, the same-class pairs agree 0.797
    at distance 2, 0.696 at distance 3, 0.696 at distance 4 and 0.479 at distance 5 or more, against 0.336 by
    chance; at the other place, 0.479 / 0.248 / 0.347 / 0.323, and at 29, 0.28 to 0.34 beyond distance 4. So that
    colouring is close to the reduction at one place above 3, at odd and at long distance. The 4-colourings over
    `ℚ(√47)` show nothing of the kind at 11 or 19, levels 1 and 2 (0.232 and 0.242 beyond distance 4): they are not
    close to a colouring that factors through those levels.
Not done: whether `χ(ℚ(√47)²)` is 4 or 5; the fields `d = 83, 107, 143, 167, 203, …` (settled on 3 October by
Theorem W, below); the four-colour case of the local–global question (`ℚ(√167)`); smaller witnesses (the
smallest graphs have 71 vertices, for `d = 455`, and 76, for `d = 11`). Nobody outside the project has
refereed this.

## Three colours and characters: Theorem W (3 October)

- **Theorem W** (`notes/winding_lemma.md`): a Cayley graph of an abelian group maps to the odd cycle `C_{2k+1}` if
  and only if some character sends every generator into `[k/(2k+1), (k+1)/(2k+1)]`; for `k = 1`, it is 3-colourable
  if and only if some character sends every generator into `[1/3, 2/3]`. The proof lifts a 3-colouring to signs
  `±1` on the edges, notes that squares have zero winding, and averages the signs over the group; the averages
  define the character. The first two steps (squares do not wind; the winding of a closed walk) are the discrete
  winding number of Krebs and Sankar (arXiv:2410.11028), which we had missed at first; the averaging and the
  characterisation are new as far as we know. It gives Payan's theorem and the exponent-4 case of Krebs and Sankar
  at once, and the three-colour case of Katznelson's question: every set of Bohr recurrence is a set of 3-chromatic
  recurrence (not stated in Griesmer, arXiv:2108.02190, Host–Kra–Maass 2016 or arXiv:2603.05490; Katznelson's own
  paper we could not read).
  - **Checks.** 3 888 random Cayley graphs of `ℤ/m × ℤ/n` (SAT against the character criterion; `circ_test.py`);
    all 1 747 distance graphs `G(ℤ, D)` with `D ⊆ [1, 24]`, `|D| = 3`, against SAT on long segments, which also
    reproduces Zhu's list of the 74 sets that need four colours (`distgraph_test.py`); 40 pairs `(d, D)` over fields
    known to be 2- or 3-colourable, all feasible. `tests/test_winding.py` repeats smaller versions.
  - **The test for a plane.** Over `F = ℚ(√d)` the unit vectors with denominator `D` generate a group of rank at most
    4, so the character question lives on a 4-torus. In the coordinates `(a, b, c, e)` the strips are thin (up to
    364 periods across the torus for `d = 83`, `D = 510`), and SCIP did not decide the formulation in `θ` within
    10 minutes; in relation space (`f_u ∈ [1/3, 2/3]` per unit vector, `⟨r, f⟩ ∈ ℤ` for an LLL-reduced basis of the
    integer relations, `ℓ¹`-norm at most 17 there) it decides in about a second (`kapparel.py`).
  - **Exact certificates.** `certify_w2.py` branches on the integer values `⟨r, f⟩` (fail-first) and stores a rational
    Farkas vector at every leaf; `check_w.py` rechecks a certificate with integers and fractions only. A first
    version that branched in a fixed order made no visible progress in 13 minutes and was stopped. The minimal
    infeasible subset found by greedy deletion (28 of the 54 vectors for `d = 83`) gave the largest tree (98 300
    nodes, 20 minutes); the full set of 54 gave 6 886 nodes in 5 minutes: more constraints, smaller tree.
  - **Results.** Infeasible and certified: `d = 83` (`D = 510`), `107` (`1170`), `143` (`1740`), `167` (`1560` and
    `1680`), `203` (`1530`), every field that `notes/local_global.md` listed as open for three colours. So
    `χ(ℚ(√d)²) = 4` for `d = 83, 107, 203` (with Fischer's bound for `d ≡ 3 (mod 8)`), `4 ≤ χ(ℚ(√143)²) ≤ 5`, and
    `χ(ℚ(√167)²) ≥ 4`; `χ(ℚ(√d)²)` is known for every squarefree `d < 143` except 47. The certificates for 107, 143
    and 167 were computed by a cloud worker (share J) and rechecked here.
  - **Why the growth searches failed.** For `d = 83, D = 510`, growth stopped at 6 008 points because a 3-colouring of
    the 2-ball extended to all 215 478 candidates, although `Cay(ℤU, U)` is not 3-colourable: the obstruction does
    not lie in a small ball. The relations used have length up to 17, and the proof averages over all translates;
    our guess (not a result) is that finite witnesses with these directions are large.
  - **`D` must be even.** For odd `D`, `a + b + c + e` is odd for every unit vector, so the character
    `½(a + b + c + e)` takes the value 1/2 on all of them. The control `D = 1105` used at first proves nothing about
    the fields: its unit vectors are all rational. The infeasible denominators found are all multiples of 6, but
    some multiples of 6 are feasible (`D = 1170` for `d = 203`), and so are the even controls with irrational
    vectors `(107, 1450)`, `(143, 1752)`, `(167, 1820)`, `(203, 1590)`.
  - **Four colours.** The analogue fails (`K₄` as a Cayley graph of `(ℤ/2)²`). As a sufficient test for
    4-colourability (a character into `[1/4, 3/4]`), the `D = 240` directions of `ℚ(√47)` are infeasible in floating
    point: no 4-colouring of the growth module is induced by a character. Other 4-colourings are not excluded
    (Theorem W fails at four colours), so this does not rule out those searches either way.
  - **Referee.** A separate agent refereed the note (theorem, proof, certificates, literature). Verdict: the theorem
    and the five field results hold. Corrections applied: the attribution of steps 1–2 to Krebs and Sankar; an
    invariant mean in place of the ergodic measure; the `κ(D)` endpoint statement; the `D = 1105` control;
    `check_w.py` now raises errors instead of asserting and accepts only integers and exact fractions (a new test
    feeds it mutated certificates). Its own tests: 132 874 symmetric connection sets on 42 groups of order at most 27
    and 24 240 random ones, for `C₃`, `C₅` and `C₇`, with no mismatch; an independent checker agrees on every
    certificate.
  - **Under way.** `scan_all.py` runs the test with certificates over every squarefree `d ≡ 11 (mod 12)` up to 2000
    (shares K, L, M and N); see the next section.
  - **Two more corollaries** (added to the note and the paper). (i) In every abelian group a set of Bohr recurrence
    is a set of 3-chromatic recurrence: the case of three colours of Katznelson's question, which is open in general
    (Griesmer, arXiv:2108.02190, notes that the answer is not known for any countably infinite abelian group). The
    exact statement is a characterisation: `S` is 3-chromatically recurrent iff it meets `{g : ‖ξ(g)‖ < 1/3}` for
    every character `ξ`. (ii) A 3-colourable Cayley graph of a finitely generated abelian group (for example of
    `ℤ^d`) has a periodic 3-colouring, and 3-colourability is decidable: the good characters form a finite union of
    rational polytopes. This answers Problem 4.6 of Abrishami, Esperet, Giocanti, Hamann, Knappe and Möller
    (arXiv:2411.01951) for abelian Cayley graphs with `χ ≤ 3`; they had answered it for 2-ended graphs (yes) and
    some ∞-ended ones (no).
  - **Literature check by a separate agent (12:00).** It found neither corollary nor Theorem W in the literature,
    and three places where they answer something that was asked (each quote checked here in the source):
    Glasscock, Koutsogiannis and Richter (Bull. Amer. Math. Soc. 59 (2022), arXiv:2106.11393), Question 3: "Is it
    true that for all 3-colorings N = A1 ∪ A2 ∪ A3, the set (A1 − A1) ∪ (A2 − A2) ∪ (A3 − A3) is a Bohr0 set?" (they
    prove two colours, Theorem 4.9). Corollary (i) answers yes, with one frequency and radius 1/3. Alweiss
    (arXiv:2511.21680, §3): "at least 3 colors are necessary for any example answering Katznelson's Question in the
    negative"; now at least 4. Vallentin, Weißbach and Zimmermann (arXiv:2407.03513): "it is not known whether
    χ(Λ) is computable", and they ask whether a periodic colouring with χ(Λ) colours always exists; corollary (ii)
    settles both when χ(Λ) ≤ 3. Katznelson's 2001 paper could not be read (paywall; the author's copy returns 403).

## Five and six directions: Eng, Harris, Krebs, Meeks and Schmidt's question (3 October, exploratory)

- Eng, Harris, Krebs, Meeks and Schmidt (arXiv:2511.10813, November 2025) define `χ_max(n)`, the largest chromatic
  number of a Cayley graph generated by `n` plane unit vectors, prove `χ_max(3) = χ_max(4) = 3` and ask about
  `n ≥ 5` (the Moser spindle, with seven directions, gives `χ_max(7) ≥ 4`). By Theorem W a configuration is
  3-colourable iff its relation lattice `R` admits `f ∈ [1/3, 2/3]^n` with `⟨r, f⟩ ∈ ℤ` for all `r ∈ R`. When `R`
  has rank 2 and `c_1, …, c_n ∈ ℤ²` are the columns of a basis, this reads: some `y ∈ Σ c_j + 2ℤ²` has
  `3y ∈ Σ [−c_j, c_j]`.
- `chimax/cols.py` (scratch): all saturated rank-2 lattices with columns in `[−3, 3]²` for `n = 5` (370 without a
  character) and `[−2, 2]²` for `n = 6` (98 without a character): none is realised by unit vectors with distinct
  directions (least squares from 40 random starts each; a numerical search, not a proof). Rank-2 groups (all
  vectors in one lattice, on one ellipse): every 5- and 6-subset of the vectors of norm `N < 400` of 14 binary forms
  has a character. Evidence for `χ_max(5) = χ_max(6) = 3`, not a proof. The only quadratic orders where the local
  argument at 2 or 3 does not already give a character are `ℚ(√−m)` with `m ≡ 11 (mod 12)`.

## Theorem W in Lean, a referee of the corollaries, and aperiodic colourings (3 October)

- **Lean.** A separate agent formalised the case `k = 1` of Theorem W for finite abelian groups
  (`lean/TheoremW.lean`): a proper 3-colouring `c : G → ZMod 3` of `Cay(G, S)`, `S` symmetric, gives a character
  `ξ : closure S →+ AddCircle 1` with every `ξ s` represented by a real number in `[1/3, 2/3]`. The proof follows the
  note: winding sums of walks, squares do not wind (so the sum is invariant under permutations of the steps), and
  the average `ξ₀(s) = (F(s)/(3|H|) + 1)/2` over `H = closure S`. No `sorry`; only `propext`, `Classical.choice`
  and `Quot.sound`. Rebuilt here from the source (16 s against the shared Mathlib), replayed with `leanchecker`, and
  `PrintAxioms.lean` matches `axioms.expected`. Commit 5b6c92a2.
- **Referee of the two corollaries** (a separate agent; its scripts stay in the scratch area). Verdict: both
  correct as stated in the corollaries; the fixes, all applied to the note and the paper:
  - the abstract and the text around the periodicity corollary omitted "finite connection set", without which the
    statement is false (for irrational `α` and `S = {n : ‖nα‖ ≥ 1/3}`, `Cay(ℤ, S)` is 3-colourable but `S` meets
    every `Mℤ`, so no proper colouring is periodic); the case `χ = 2` needs the parity character (now said);
  - "for `ℤ` optimal colourings are periodic" is false as worded (`G(ℤ, {1, 4})` has about `1.38^L` 3-colourings of
    a segment of length `L`): now "there are periodic optimal colourings";
  - the argument that the radius `1/3` is sharp only showed that the union of difference sets is
    `U = {n : ‖nα‖ < 1/3}`, not that `U` contains no `{n : ‖nβ‖ < δ}` with `δ > 1/3`; the referee's argument through
    the closure `H` of the multiples of `(α, β)` in `𝕋²` is now in both texts;
  - smaller points: define Bohr neighbourhoods (Griesmer, Definition 1.2); `S = −S` and `0 ∉ S` in the proof for
    `ℕ`; "locally finite graph" in Problem 4.6 of Abrishami et al.; decidability for lattices assumes the strict
    Voronoi vectors are given in lattice coordinates.
  - Its computations: all 3-colourings of `ℤ/P`, `P ≤ 16` (about 6.5·10⁷), read as periodic colourings of `ℕ`,
    satisfy the corollary with `α = j/P`; 708 SAT colourings with `17 ≤ P ≤ 100`; 23 968 rotation codings
    `n ↦ colour({nθ})` over 3-coloured arcs (every valid `α` is then `mθ`; all pass with `1 ≤ m ≤ 6`); for the golden
    `θ` and 50 001 values of `β` with `δ = 1/3 + 10⁻⁴`, a witness `n ≤ 562` every time. These test periodic colourings
    and rotation codings only. A web search found no earlier answer to Question 3 of Glasscock, Koutsogiannis and
    Richter.
- **Many colours: periodicity fails** (Proposition in the note and the paper). For finite `F` and
  `S_F = (F − F) ∖ {0}`, the proper `|F|`-colourings of `Cay(Γ, S_F)` are exactly the tilings by `F` (each translate
  `x + F` is a clique of size `|F|`, so it meets every colour class once). With Greenfeld and Tao's counterexample to
  the periodic tiling conjecture (Ann. of Math. 200 (2024), 301–363; in `ℤ² × G₀` and in `ℤ^d`), some Cayley graphs
  of `ℤ^d` have no periodic proper colouring with `χ` colours. Since every automorphism of a connected Cayley graph of
  `ℤ^d` is affine (Morris, Morris and Verret, New York J. Math. 22 (2016), after Ryabchenko), this gives a negative
  answer to Problem 4.6 of Abrishami et al. for Cayley graphs of `ℤ^d`, against the positive answer for `χ ≤ 3`. We
  found no earlier statement (web searches; the June 2025 version of Abrishami et al. does not mention tilings); it
  is a direct translation of Greenfeld and Tao's theorem. Open: the least such `k` (at least 4), periodicity for
  Cayley graphs of `ℤ²` (single tiles of `ℤ²` tile periodically, Bhattacharya 2020), and decidability of
  `k`-colourability for `k ≥ 4` (Greenfeld and Tao's undecidability of monotiling is for periodic subsets).
- **The answer to Question 3 of Glasscock, Koutsogiannis and Richter, in Lean** (`lean/Recurrence.lean`). A
  separate agent proved `GKR.question3` (for every `c : ℕ → Fin 3` there is `α : ℝ` such that every `n > 0` with
  `|nα − round(nα)| < 1/3` has some `m` with `c m = c (m + n)`) and `GKR.chromatic_recurrence` (the form for `ℤ` and
  any `S ⊆ ℤ ∖ {0}` meeting every `{s : ‖sα‖ < 1/3}`), from `TheoremW.theoremW_finite`: two equal colour windows
  (pigeonhole) make the colouring periodic, the induced colouring of `ZMod P` is proper for the forbidden steps,
  Theorem W gives a character on the subgroup they generate, it extends to `ZMod P` because ℝ/ℤ is divisible
  (Baer's criterion in Mathlib), and compactness of `UnitAddCircle` gives one `α` for all steps. Rebuilt here from
  the source (11 s), replayed with `leanchecker`, axioms `[propext, Classical.choice, Quot.sound]`.
- **Circular cliques below 4** (in progress when written). Doubling the colour of a `K_{p/q}`-colouring
  (`σ = 2δ − p`) made squares rigid for odd `p` and `p/q < 4`, which extends Theorem W to every circular clique below
  4; a separate agent formalising it found a simpler argument with the lift `δ ∈ [q, p − q]` itself (any `p`): two
  sides of a square differ by a multiple of `p` of size at most `2(p − 2q) < p`. `lean/TheoremWplus.lean` proves it
  for finite abelian groups, with the converse; rebuilt here (20 s), replayed with `leanchecker`, standard axioms.
  Computer tests before the proof: no counterexample to `χ_c = 1/κ` among circulants up to 20 vertices (`χ_c < 4`),
  several groups `ℤ/a × ℤ/b`, and 2 400 random graphs for eight cliques. The bound 4 is sharp (`K₄`). A referee
  agent is checking the proof and the literature (in particular Problem 3 of Liu's 2008 survey on distance graphs).

## Theorem W⁺ refereed: circular colourings below 4, and Liu's Problem 3 (3 October)

- **Statement.** For `p ≥ 2q ≥ 2` with `p < 4q`, an abelian Cayley graph `Cay(Γ, S)` maps to `K_{p/q}` if and only if
  a character maps `S` into `[q/p, 1 − q/p]`. So `χ_c = 1/κ(S)` whenever `χ_c < 4`, and the bound 4 is sharp (`K₄`).
  The paper `papers/winding` is rewritten around it (now *Circular colourings of abelian Cayley graphs below four
  come from characters*, 9 pages) and the note has a section on it.
- **Referee** (a separate agent with its own code; its scripts stay in the scratch area). Verdict: correct for every
  abelian `Γ`, every symmetric `S` (finite or infinite) and every `2 ≤ p/q < 4`; the `δ`-proof needs neither odd `p`
  nor the even-`p` approximation of the first draft. Points made explicit in both texts: average over `⟨S⟩`, not
  over `Γ` (counterexample: `ℤ/5 × ℤ/2`, `S = {±(1, 0)}`, `c(i, 0) = 2i`, `c(i, 1) = 3i` into `K_{5/2}`; the average
  over `Γ` gives `1/2`, not a character value); the character is well defined because closed walks sum to integers;
  for infinite groups the mean is a Banach limit (or reduce to finitely generated subgroups by compactness).
  Its computations: 14 922 tests on Cayley graphs of finite abelian groups (every symmetric `S` up to automorphism for
  cyclic groups of order 3 to 28 and 23 non-cyclic groups, 12 428 classes; and 4 079 random sparse sets), with no
  counterexample; 6 899 linear colourings `⌊pξ⌋` into `K_{1/κ}` verified; exact `χ_c` for 1 706 classes: all 528 with
  `χ_c < 4` have `χ_c = 1/κ` (37 distinct values, 66 with even numerator); 231 have `4 ≤ χ_c < 1/κ`, as expected
  above the threshold (Paley `P₁₃`: `χ_c = 5`, `1/κ = 13/2`).
- **Liu's Problem 3 answered.** Liu's survey (Taiwanese J. Math. 12 (2008)) asks: "Does there exist a 3-element set D
  with χ_c(Z, D) < 1/κ(D)?" No: if `χ_c < 4` by Theorem W⁺, and otherwise `4 ≤ χ_c ≤ 1/κ ≤ 4` by the lonely runner
  theorem for three speeds (Betke–Wills 1972, Cusick 1973). Hence `χ(G(ℤ, D)) = ⌈1/κ(D)⌉` for `|D| = 3`, and
  `χ_c = 4` exactly for `{k, 2k, 3k}` (Cusick's tight instances). Checked: `⌈1/κ⌉` agrees with Zhu's formula for `χ` on
  all 28 876 sets `D ⊆ [1, 60]` (reproduced here; the test does `D ⊆ [1, 30]`). The referee also compared Theorem W
  with Liu and Sutedja's classification of `χ(G(ℤ, {2, 3, x, y}))` (tables from Sutedja's thesis): all 6 785 pairs
  `4 ≤ x < y ≤ 120` agree; we have not checked its transcription of the tables, so the paper does not cite it.
- **Literature.** No publication states Theorem W⁺ or answers Problem 3 (Perarnau–Serra 2024 and Liu–Robinson 2020
  do not mention a solution; Liu–Robinson's Conjecture 3, `κ = μ` for `|D| = 3`, confirmed for `max D ≤ 25`, would
  give `χ_f = χ_c = 1/κ` there). Related: Krebs–Sankar (exponent 4; implied, and strengthened to "no `χ_c` in
  `(2, 4)`"); Payan 1992 with Simonyi–Tardos 2006 (cube-like graphs whose chromatic number 4 is topological); the
  same threshold 4 in circular-colouring reconfiguration (Brewster, McGuinness, Moore and Noel 2016; Brewster and
  Moore, mixing for `p/q < 4` via the wind of cycles). All cited in the paper.
- **Liu's Problem 3 in Lean** (`lean/DistLiu.lean`). A separate agent proved, from `TheoremWplus.theoremWplus_general`,
  Theorem W⁺ for distance graphs `G(ℤ, D)` with `D` finite (one periodic window by pigeonhole, the induced colouring of
  `ZMod P`, the extension of the character because ℝ/ℤ is divisible), the converse colouring `⌊p · frac(xα)⌋`, and
  the lonely runner theorem for three real speeds with a short argument of its own (the fastest runner at distance
  exactly 1/4 at `t = x/(4c)`, `x` odd; a case analysis on `b/a` with the fallbacks `x = 3, 5, 9`; checked
  numerically first for all speeds below 160). So `DistLiu.liu_problem3_iff_unconditional`: for `|D| = 3`, `G(ℤ, D)`
  maps to `K_{p/q}` iff `κ(D) ≥ q/p`, with no hypothesis. Rebuilt here against the repository's `TheoremWplus`
  (18 s), axioms `[propext, Classical.choice, Quot.sound]` for all nine theorems, replayed with `leanchecker`. The
  short proof of the three-speed case is in the paper as Lemma 10; the result itself is Betke–Wills' and Cusick's.
- **A second referee of the paper** (a separate agent; its scripts stay in the scratch area). Verdict: the mathematics
  is correct (Theorem 1 against SAT on 13 212 instances in 21 groups for 12 ratios, 0 mismatches; Zhu's formula on all
  28 876 three-distance sets up to 60; Liu's family of Theorem 17: `χ_c = 1/κ` in all 60 cases with `χ_c < 4`; the five
  certificates of the table; the Lean files compiled). The problems were attribution and description, all fixed:
  - Steps 1 and 2 for `K_{p/q}` are not ours: the integer lift with cycle sums in `pℤ` is Brewster, McGuinness, Moore
    and Noel (2016, §2.1), and the wind, with 4-cycles of wind 2 for `p/q < 4`, is Brewster and Moore (J. Graph Theory
    102 (2023), §2). Krebs and Sankar's Definition 3.5 and Proposition 3.6 are for `K₃` only. The paper and the note
    now credit them; what is claimed as new (hedged) is the averaging and the characterisation.
  - Corollary 7 is a uniform proof of known facts: for exponent 2, Payan's proof gives a generalised Mycielski graph of
    an odd cycle (Beaudou, Naserasr and Tardif, Theorem 1.4), which has `χ_c = 4` by Simonyi and Tardos; for exponent 4,
    Krebs and Sankar's argument run with the wind gives `χ_c ≥ 4`.
  - What is formalised is now stated exactly (the first two assertions of Corollary 9; the non-trivial direction of
    the first statement of Corollary 3 for `ℤ`; `TheoremW.lean` has the "only if" direction). The extension of the
    character from `⟨S⟩` to `G` was missing in Lean and is now `TheoremWplus.theoremWplus_extended` (a separate agent;
    rebuilt here, the fifty axioms match, `leanchecker` replays `TheoremWplus` and `DistLiu`).
  - Citations: Haralambis (1977) for the conjecture `κ = μ`; Perarnau–Serra §§4 and 6.2; Alon's proof and remark;
    García-Marco–Knauer–Menara's proof of Theorem 2.3; Griesmer's Definitions 1.1–1.2; the reference to Axenovich et
    al. dropped; journal data for seven entries; Naserasr–Pujol–Wang, Brewster–Noel, Beaudou–Naserasr–Tardif and
    Boshernitzan–Glasner added. Corollary 4 now states the periodic homomorphism to `K_{χ_c}` that the abstract
    promised. Smaller fixes: `S ≠ ∅`, `σ = 3 − 2δ`, the conditions for `χ(ℚ(√d)²) ≤ 3`, "our searches".
  - Not done: Katznelson's paper (2001) could not be read; Glasscock, Koutsogiannis and Richter, who cite it, say three
    colours is open.

## Six: the September hard instances fall to local repair (3 October)

- **The frontier.** In September, four colouring-guided growths at the witness orbit `d² = (9 ∓ √33)/6`
  (worker g0737, `MODE=apart`: `c(A) = c(B)` imposed, so UNSAT would be a gadget) stopped on instances that kissat
  could not decide in 6 hours at half a core: 15–20 thousand points in `L16`.
- **Local repair.** Free the last 40 points and every vertex within graph distance `r` of them, fix every other
  vertex to the previous colouring, and solve the restricted formula. At `r = 3`, three of the four instances
  (`n = 20 000`, `19 560`, `19 440`) were satisfiable in 1 to 56 seconds. Each colouring was checked against every
  exact unit edge, with `c(A) = c(B)`. The fourth (`n = 16 920`) could not be repaired at `r ≤ 3`, but
  `kissat --sat --seed=1` on the full formula found a colouring in 35 minutes. So none of the four graphs is a
  gadget. An UNSAT at radius `r` says only that the old colouring cannot be repaired there; only the full formula
  decides.
- **Not really local.** These graphs are compact: radius about 4.5 around the pair, and `r = 3` already frees two
  thirds of the vertices. Within a few steps the growth met instances again where `r = 3` fails (`n ≈ 19 600 –
  20 120`), and the workers fell back to `r = 4` and full-formula portfolios.
- **Growth resumed** with local repair before full kissat in every hard step (four cloud workers, branches
  `claude/six-gadget-*`, each with a STATUS.md and a table of every solver call). By 16:00 UTC all four were
  again at hard steps, at 16 960 to 20 120 points (local repair UNSAT for `r ≤ 3`, `r = 4` undecided after 30 to
  60 minutes), with full-formula portfolios running. No UNSAT anywhere.
- **The split-place gate, again.** The 934 growth directions have denominators only at 2, 3, 5 and 7, so they are
  integral at every place above every other prime. The first split place of degree 1 is above 37, where
  `H₃₇ ≅ 𝔽₃₇²` needs six colours (`notes/local_colourings.md`, §14); places of degree 2 give `H_{p²}`, which needs
  at least seven. So no reduction modulo a prime 5-colours these growths, as recorded in September.

## Four colours for every d ≡ 11 (mod 12) (3 October, evening)

- **From the certificates to a family.** The smallest Theorem W certificates of the scan (fewest vectors first) were
  made of one vector `(m + i n√d)/t` (`m² + d n² = k t²`) and the rational rotations with denominators 5, 25, ….
  For `d ≡ 23 (mod 24)` the classical vector `u₁ = (1 + i√d)²/(1 + d)` (Fischer 1990, Theorem 10(ii), who used it
  for additive colourings; it gives the odd closed walk of length `d`) with its mirror image and the rotations `G_N`,
  `N = 5^k`, has no character into `[1/3, 2/3]`: floating-point solver, all 47 squarefree `d ≡ 23 (mod 24)` below
  1200 with `N` the least power of 5 `≥ d`.
- **Why.** A character is a pair `(c₁, c₂) ∈ ℂ²`, and its values on `G_N v` are `Re(w̄_v γ)` with
  `w_v = c₁X̄ + c₂Ȳ` (`v = X + √d Y`), ℚ-linear in `v`. The allowed `w` form the set `S_N`; by exact polygon clipping
  `S_5`, `S_25`, `S_125` are a 12-, 20-, 28-gon around the bipartite point `N(1 + i)/2` plus the four 3-torsion points
  `(N/3)(±1 ± i)`. Induction on `k` proves this for every `k` (lifts are unique, because the new conditions at
  `ρ^{±k}` move by `Λ±`, whose nonzero classes are `√2/6` away from the allowed squares, while `P₁` has radius
  `√10/18`). Then `a(w + w′) + bz = 0` with `a = (d+1)/4 ≡ 0 (mod 6)`, `b = (d−1)/2` odd and prime to 3 has no
  solution once `5^k ≥ d/4`: the bipartite and 3-torsion parts are killed exactly as in Fischer's "1/2 and 1/3 are
  sums of unit vectors", and the small parts are too small. Nearly sharp: `N = 25` works for `d ≤ 95` and fails for
  `d = 119, …, 215` (the proof allows `d ≤ 100`).
- **d ≡ 11 (mod 24).** There `a` is odd and `{u₁, ū₁}` fails: types c, c, q for `z, w, w′` solve the relation exactly
  after choosing lifts, so that set has a character for every `k`. `limit.py` decides
  the large-`N` question for any finite set of vectors (a character with values in `{1/3, 1/2, 2/3}`, a computation in
  `(ℤ/6)⁴`); for `d = 11` no pair of vectors works and 20 triples do. The uniform choice: add `u_n` with
  `n ≡ 3 (mod 4)` and `n ≡ 1 (mod 3^{s+1})`, `s = v₃(d + 1)`, e.g. `n = 1 + 2·3^{s+1}`. Proof: Lemma 5 (an integer
  relation among elements of `S_N` holds exactly for their torsion parts when `N > 6r Σ|m_j|`), then at 3 the
  rational slice is bipartite, at 2 the slice of `u_n` is bipartite iff that of `u₁` is 3-torsion, and at 3 the slice
  of `u_n` is 3-torsion iff that of `u₁` is: contradiction. `limit.py`: infeasible for all 191 squarefree
  `d ≡ 11 (mod 24)` below 5000.
- **Result** (`notes/four_colours_11_mod_12.md`, draft `papers/four-colours/`): `χ(ℚ(√d)²) ≥ 4` for every
  `d ≡ 11 (mod 12)`; so a real quadratic plane needs four colours exactly when `d ≡ 11 (mod 12)`, and with Fischer's
  and Moorhouse's bounds `χ = 4` for all these `d` except possibly `d ≡ 47, 143, 167 (mod 168)`. It rests on Theorem W
  (not constructive) and a hand proof; no explicit finite graph is given.
- **Checks.** `structure_lemma.py` (exact: Lemmas 1–3, `S_{5^k}` for `k ≤ 3`); exact certificates checked by both
  checkers for `d = 23, 47, 71, 95` (`N = 25`), `119, 143, 167, 191, 215` (`N = 125`) and, for `d ≡ 11 (mod 24)`,
  `d = 11, 35, 59` (`N = 25`) and `83, 131, 155` (`N = 125`); floating-point solver at the proof's `N` for
  `d = 11, 35, 59, 83, 131, 179` (for `107` and `227` it did not finish in 600 s); `d = 1643`, the value the scan
  could not certify, is infeasible with `N = 3125` (88 vectors). The local union certificate for 1643 (six
  denominators) stopped at its 6-hour limit without a certificate.
- **Two referees** (separate AI agents, each with its own exact code; their scripts stay in the scratch area).
  - *Theorem 1a.* Proved, assuming Theorem W; no error and no gap; 12 minor points (title, de Bruijn–Erdős gives
    `χ ≥ 4` and then `χ = 4` by deleting vertices, Fischer's "additive" means a homomorphism from the group `C₀`
    generated by the unit vectors, his Theorem 8 versus Moorhouse's Theorem 8.6, two one-line justifications in §2,
    distinctness in Lemma 1, `k = 0` in the base case, paths, the lifts that make `{u₁, ū₁}` feasible for every `k`
    when `d ≡ 11 (mod 24)`, lowest terms). It recomputed `S_{5^k}` exactly for `k ≤ 4` (equality in Proposition 1),
    sampled `10⁷` points, and found the strengthening `d < 21N/5` (`3|u| + 4|v| ≤ 5/6` on `P₁` against
    `3|u| + 4|v| ≥ 7N/2` on the bipartite coset), which its exact decision of the question for `N = 5, 25, 125, 625`
    shows to be sharp: infeasible exactly for `d ≤ 95`, `503`, `2615`. Best character for `d = 23, 47, 71`
    (`N = 25`): `max min ‖ξ‖ = 17/56 < 1/3`.
  - *Theorem 1b.* Theorem 1 proved in both cases, assuming Theorem W and the quoted upper bounds; Steps 1–3
    re-derived; the type logic decided completely by two methods (the mod-6 image of the relation lattice, and a full
    period box) for every `d ≡ 11 (mod 24)` below 20 000; `N = 25` for `d = 11` decided exactly (infeasible, best
    margin `−2/105`). One real error, in the statement only: Theorem 1b allowed every integer `n`, and for negative
    `n` the coefficient sum is not `2n(n + d)`; exact counterexample `d = 59`, `n = −17`, `N = 5`. Now "positive
    integer `n`" (the theorem uses `n = 1 + 2·3^{s+1}`). Also: `b ≡ 2 (mod 3)`, not 1; 28 infeasible triples for
    `d = 11`, not 20 (our search had stopped at 20); the conditions on `n` are sufficient, not necessary.
  - Both sets of fixes are in the note and the paper.
- **A p-adic corollary.** `χ(ℚ_p²) ≥ 4` for every prime `p ≥ 5`: by the Chinese remainder theorem some
  `d ≡ 11 (mod 12)` has `d ≡ 1 (mod p)`, so (Hensel) `ℚ(√d)` embeds in `ℚ_p` and its plane is an induced subgraph of
  `ℚ_p²`. Before, the 27 explicit graphs gave this only for `7 ≤ p < 2 129 503 819`, and Chebotarev's theorem shows
  that no finite set of fields can do better; here `d` depends on `p` (for `p = 2 129 503 819`, `d = 21 295 038 191`).
  The second referee checked it (no error, no gap; 671 primes checked, and the set of Theorem 1b for `d = 11`,
  `N = 25`, embedded in `ℚ₅²` to precision `5⁴⁰`); its wording points are applied. A finite witness exists
  (de Bruijn–Erdős, or König's lemma) but is not exhibited. Note added to the p-adic draft.

## Theorem 1 in Lean (3 October, night)

- **What is proved.** `lean/FourColours.lean`: `FourColours.not_colorable_three` — for every positive integer
  `d ≡ 11 (mod 12)` the unit-distance graph of `ℚ(√d)²` is not 3-colourable — with `FourColours.no_character` (the
  arithmetic half: for the explicit set `U = G_N·{e, u₁, ū₁, u_n}` no character of `ℤU` maps `U` into `[1/3, 2/3]`).
  `lean/TheoremWInf.lean`: Theorem W for every abelian group and finite `S` (and for `K_{p/q}`, `p < 4q`), in the
  direction colouring ⟹ character. `lean/PadicFour.lean`: Corollary 3, `χ(ℚ_p²) ≥ 4` for every prime `p ≥ 5`, and the
  same over every field of characteristic 0 containing a square root of some `d ≡ 11 (mod 12)`. Only `propext`,
  `Classical.choice` and `Quot.sound`.
- **How.** Three cloud shares, one per file, from a written plan; each built its file against Mathlib, checked the
  axioms and replayed it with `leanchecker` before pushing. The integration (the unconditional p-adic statements,
  the combined registrations, commit ec7b021a) was checked by running the Lean workflow's commands on a separate
  machine — full build of the 40 libraries, empty axiom diff, `leanchecker` on all 40 modules
  (`lean/VERIFY_ec7b021a.md`) — because the repository's GitHub Actions minutes for the month were used up (the CI
  run on ec7b021a was cancelled to avoid charges).
- **A cruder structure lemma.** The formal proof does not use the polygon `P_k`. By induction from `k = 0`: every
  point of `S_{5^k}` is `N((1 + i)/2 + t) + x` with `|x|² < 1/18`, or `N((α + βi)/3 + t)`. At `k = 0`, `S_1` is the
  square `([1/3, 2/3] + ℤ)²`, whose corners are the points of type `q`; in the step, the new conditions at `ρ^{±(k+1)}`
  shift by `(3 ± 4i)^{k+1} t̄/5`, which is `(a + bi)/5` with `a ≡ ±2b (mod 5)`, and a nonzero class is at squared
  distance at least `1/18 = (7/30)² + (1/30)²` from the allowed square, while the type `q` points are excluded by a
  congruence modulo 15. This proves Theorem 1 with a larger `N`, not the sharp bound of Theorem 1a.
  `data/quadratic_planes/winding/family/crude_check.py` rechecks the numerical facts in exact arithmetic.
- **The theorem W for infinite groups** averages the winding sums over boxes `{Σ t_j s_j : 0 ≤ t_j ≤ n}` (the shift
  by a generator changes a box sum by at most a face) and takes the limit along an ultrafilter on `ℕ`; the share
  also did `K_{p/q}`.

## Six: where the graph can hide, and the geometric chromatic number (3 October, night)

- **Where it cannot be.** A unit-distance graph with a representation over a field `L` (a map to `L²` preserving the
  relation `(x − x′)² + (y − y′)² = 1`) is coloured by any colouring of `L²`. So a 6-chromatic graph has no
  representation over `ℚ₂, ℚ₃, ℚ₇, ℚ₁₁, ℚ₂(√3)` or any other field whose plane is 5-colourable; in a number field
  this is the field screen of `notes/local_colourings.md`. Fields with no local obstruction (`L16` and the like) are
  where the searches already run.
- **A different certificate.** If the plane were 5-colourable, the isometry group (amenable as a discrete group)
  would give a random 5-colouring whose law is invariant under isometries, so `P(c(x) = c(y))` would depend only on
  `|x − y|` (and, in the plane over a number field, only on the Galois orbit of the squared distance). A finite graph
  `G` with weights `w` on pairs, summing to zero in each distance class, such that every 5-colouring of `G` has
  `Σ w_p [p monochromatic] < 0`, would therefore prove `χ(ℝ²) ≥ 6`; the check is one UNSAT proof. The rotated copies
  that de Grey's construction pays for in vertices come free. Matolcsi, Ruzsa, Varga and Zsámboki (arXiv:2311.10069)
  use the same amenability for the fractional chromatic number (a 27-vertex graph with geometric fractional
  chromatic number 4). Toy case: the unit rhombus forces its tips (distance `√3`) alike in every 3-colouring; one
  more point at distance `√3` from one tip and 1 from the other gives a pair at distance `√3` that is never alike, so
  five points prove `χ ≥ 4` this way.
- **Under way.** A cloud share (branch `claude/six-geometric`) checks the literature for the integral version,
  builds the LP (column generation with CP-SAT pricing) and an independent certificate checker, calibrates on
  `χ ≥ 5` (how small a graph suffices, against 509), and then runs it at five colours on the project's graphs. No
  result yet.

## Three colours for every number field (4 October, early morning)

Question: does the machinery of Theorem 1 (Theorem W, and the shape of the characters along the rational rotations of
denominator `5^k`) decide three colours for every number field, not only for real quadratic ones? Answer: yes
(`notes/three_colours_number_fields.md`, Theorem B).

- **The reduction (Lemma B1).** For a number field `F` with `i ∉ F`, a 3-colouring of `F²` gives, for every finite
  set `V` of unit vectors, an element `β ∈ L = F(i)` with `Tr_{L/ℚ(i)}(βv) ∈ E` for all `v ∈ V`, where `E` is the set
  of the types c and q of Proposition 1. The proof is that of Theorem 1, with Lemma 5 applied to `ℤ[i]`-relations.
- **Localisation (Lemma B2).** By compactness and weak approximation for the norm-one torus, either a 2-adic
  half-character works on all unit vectors of `F ⊗ ℚ₂` (then `χ ≤ 2`, and Theorem A gives a ramified prime above 2),
  or a 3-adic one with values in `{(±1 ± i)/3} + ℤ₉` works on all unit vectors of `F ⊗ ℚ₃`.
- **The places above 3 (Lemmas B3–B5).** The 3-adic case comes from a single place and from its residue field, and
  exists only when the residue degree is 1: for odd `f ≥ 3` no `𝔽₉`-linear map `𝔽_{3^{2f}} → 𝔽₉` sends the
  `(3^f + 1)`-th roots of unity into the non-squares of `𝔽₉` (elementary proof through `λ⁴ = −1` and the
  independence of characters; exhaustive checks for `f = 3, 5`).
- **Theorem B.** `χ(F²) ≤ 3` iff a prime above 2 ramifies in `F(i)` or a prime above 3 has residue degree 1. It
  contains Theorem 1, gives `LG₃` for every number field, and decides the local fields (`χ(ℚ₂₇²) ≥ 4`, for instance).
- **Explicit family (Proposition B9).** Every real field containing `√a` and `√b`, `a ≡ 2 (mod 3)`,
  `b ≡ 7 (mod 8)`, needs four colours: the relations `(1 + c)(u_c + ū_c) = 2(1 − c)` for `c = a, b` force the vector 1
  out of type q at 3 and out of type c at 2. For `a = b` this is Theorem 1a. A Lean share (branch
  `claude/lean-two-roots`) formalises it.
- **Computer checks through Lemma B1 alone** (exact, three implementations: Python with PARI's `matrixqz`, PARI/GP
  alone with `matkerint`, and the first referee's with `matsolvemod`): `ℚ(√2, √7)` (27 vectors, then 5 after greedy
  deletion), `ℚ(2cos(2π/7), √7)` (44 vectors), `ℚ(√3, √5)`; controls stay feasible. Exact certificates for
  `ℚ(√2, √7)` (50 and 70 vectors) are accepted by a separate checker. With the 7-adic colouring, `χ(ℚ(√2, √7)²) = 4`.
- **Referees.** Two separate agents checked the proof with their own programs. Neither found an error. Both found
  the same two small gaps (why the `ℚ(i)`-span of `T` is a field; the parity of `[K : ℚ₂]` in Corollary B8), now
  closed, and several wording points, now fixed. The second referee caught an overclaim in a draft corollary: of the
  five admissible biquadratic fields listed, three already contain some `√d` with `d ≡ 11 (mod 12)`; only
  `ℚ(√2, √31)` and `ℚ(√2, √55)` are new. The first referee pointed out that fields containing `√3` and some `√q`,
  `q ≡ 2 (mod 3)`, were already known to need four colours (`notes/local_colourings.md` §11, Theorem 5); the note now
  names both earlier families. The first referee also tested 23 random quartic and sextic fields with an independent
  implementation: every prediction checked agreed with Theorem B.

## Circular chromatic number of a field plane (4 October, early morning)

- **Upper bounds from residue planes (Proposition C1).** At a place with residue field `𝔽₇`, the map
  `a + bi ↦ 2a + 3b` takes only the values 2, 3, 4, 5 on the norm-one elements of `𝔽₄₉`, so `F²` maps to the circular
  clique `K_{7/2}`. Only `p = 3` and `p = 7` give bounds below 4 at level 1.
- **`χ_c(ℚ(√11)²) = χ_c(ℚ₇²) = 7/2`** (`notes/circular_planes.md`, Theorem C), while `χ = 4` for both. The lower
  bound: 70 unit vectors `G_25{1, u_1, ū_1, u_7, ū_7, u_19, ū_19}` admit no character into the open interval
  `(2/7, 5/7)`; exact certificate (17 744 nodes), separate exact checker, then Theorem W⁺. A MIP solver had returned
  exactly `2/7` as the best value. A referee (separate agent) is checking it.
- **No value between 2 and 3** (Corollary B6): the proof of Theorem B shows that a homomorphism to `K_{p/q}` with
  `p/q < 3` forces case (c).
- **Open.** Is there a gap `(3, 7/2)` for every number field? Along the rotations alone there are characters with
  `min ‖ξ(γ)‖ = 3/10` at every level tried; they look 5-adic, which a whole field plane should kill. `ℚ(√35)`: solver
  value `2/7`, certificate under way. `ℚ(√23)`, `ℚ(√47)`: the solver did not finish in 300 s.

## Circular colourings: referee, `ℚ(√35)`, and the local values below 4 (4 October, morning)

- **Referee.** A separate agent checked Theorem C for `ℚ(√11)` and `ℚ₇` with its own exact checker (it rebuilds
  `U = G_25 V` in its own arithmetic and checks that the 66 relations generate the whole relation lattice): correct.
  It found one false statement in the note, which I had also noticed: 7 is not inert in `ℚ(√23)` but splits
  (`23 ≡ 3² (mod 7)`), so `χ_c(ℚ(√23)²) ≤ 7/2`. It also found a hole in `check_open.py`: a zero relation has an empty
  open range, so a branch on it with no children closed any node. The certificates contain no zero relation, so
  nothing changes, but the checker and the builder now reject zero relations, and a test forges such a certificate.
  Smaller points (Moorhouse's Corollary 8.3 is about real quadratic fields only; `χ_c(ℝ²) > 4` follows from de
  Grey's theorem; "no earlier non-integral value") are fixed in the note.
- **`χ_c(ℚ(√35)²) = 7/2`.** The certificate (14 199 nodes) is accepted by `check_open.py` and by the referee's
  checker, generalised to any `d` (`check_open_indep.py`), which shares no code with it.
- **Locally constant colourings give only 2, 3 and 7/2 below 4** (`notes/circular_planes.md`, Proposition C2, not
  yet refereed). A character of `O_w/𝔪^k` that keeps the unit vectors farther than `1/(2p)` from 0 factors through the
  residue field (the elements `(1 + π^J x)/σ(1 + π^J x)` move the values along a whole coset of `(1/p)ℤ/ℤ`
  otherwise). At the residue level, `κ₁ = 1/3` at `(p, f) = (3, 1)`, `2/7` at `(7, 1)`, below `1/4` for every
  `p ≡ 3 (mod 4)` from 11 to 383 with `f = 1`, and 0 for `(3, 3), (3, 5), (7, 3), (11, 3)`; at `p = 2` it is 0. This
  suggests a circular local–global question: is `χ_c(F²) ∈ {2, 3, 7/2}` whenever it is below 4? It predicts
  `χ_c(ℚ(√23)²) = 7/2` and `χ_c(ℚ(√59)²) = 4`.
- **The residue-field values for every `(p, f)`** (Proposition C3). The sum of `e(Tr(bz)/p)` over the norm-one torus
  `μ_{q+1}` is minus a Kloosterman sum (Davenport–Hasse), so it is at most `2√q` (Weil). Hence every functional
  vanishes somewhere on `μ_{q+1}` when `f ≥ 3`, and for `f = 1` some value lies within `1/4` of 0 once
  `p ≥ 1001`; a computation covers `11 ≤ p < 3000`. So `κ₁ > 1/4` only at `(3, 1)` and `(7, 1)`, and Corollary C4
  holds for every local field: a locally constant colouring of one completion gives, below 4, only the bounds 2, 3 or
  `7/2`.
  (The referee proposed the same route for `f ≥ 3`, and checked `f = 1` up to 5000 with the count
  `#{N(x) = c, Tr x = a} = 1 − η(a² − 4c)`.)
- **Infinitely many fields with `χ_c = 7/2`** (Corollary C5): every number field containing `√11` or `√35` with a
  place above 7 of residue degree 1, such as `ℚ(√7, √11)` and `ℚ(√2, √35)`, and every finite extension of `ℚ₇` with
  residue degree 1.
- **`ℚ(√23)` and `ℚ(√59)` numerically.** With an LLL-reduced relation basis, SCIP gives `max_ξ min_U ‖ξ‖ = 2/7` for
  `ℚ(√23)` (the 70-vector set of Theorem C); the exact certificate is being built. For `ℚ(√59)` the same set gives
  0.2638 (a generic character with irrational-looking values), so it does not reach `χ_c ≥ 4`; a larger set is
  needed. Without the LLL step the solver had failed on these fields (the referee saw SCIP report a wrong 0 on an
  unreduced basis), so the earlier 'did not finish' entries were numerical, not mathematical.
- **Paper.** `papers/three-colours/` (eleven pages): Theorem B, Proposition B9, the corollaries, Theorem C and the
  local values. A referee read it with its own programs: no mathematical error; the fixes concern attributions
  (the 'admissible' fields of the two-colour paper are a stronger notion than 'split above 2 and 3'), an overstated
  'first exact value' (now 'first non-integral value'), the citation for `χ(ℚ(√2, √3)²) = 4`, the theorem letters,
  'into' → 'onto' in Proposition C2, and a qualifier that Proposition C3 now removes.

## A gap above 3 for the circular chromatic number (4 October, morning)

- **Theorem D** (`notes/circular_planes.md` §5, `papers/three-colours/` Section 9). If `χ(F²) ≥ 4` for a number field
  `F`, then `χ_c(F²) ≥ 56/17 ≈ 3.294`; with a computer-assisted step, `χ_c(F²) ≥ 10⁷/3001611 > 3.3315`. With
  Corollary B6: the circular chromatic number of the plane over a number field is 2, 3 or at least 56/17 (larger than
  3.3315 with the computer-assisted step).
- **How.** The proof of Theorem B goes through with `[1/3, 2/3]` replaced by `[r, 1 − r]` as long as the probe
  `S_N^(r)` (`N = 5^k`) keeps its shape: the type c component `c*_N + P_k^(s)` and the four type q components, now
  hexagons of radius `√2(1/3 − r)` instead of points. A separate agent proved this for `17/56 < r ≤ 1/3` and every
  `k` (Proposition D1: a base case of 25 classes, three of them excluded by three-term linear certificates, and two
  induction lemmas whose thresholds are `(11 − 31s)/25 > s` and `ε < 5/168`, both equivalent to `r > 17/56`).
  `17/56` is sharp for a statement valid for every `k` (extra isolated points at `N = 5, 25, 125, 625`), but the
  theorem only needs large `k`: exact enumeration of `S_N^(r)` (unions of rational polygons) shows that at
  `r = 0.3001611` only the main components remain from `k = 17` on, and the thresholds of the induction step are
  below `0.30005568` for `k ≥ 12` and non-increasing.
- **Referee.** Another agent rechecked everything with its own exact programs (`probe/indep/`, no shared code): no
  error in Theorem D or Proposition D1. It found secondary errors, now fixed: one base-case threshold (`3/8`) holds
  only for the minimal shifts, which is all that is needed since `s(1 + √2) < 3/5`; a wrong file reference; a too
  broad 'values with denominator 56'; an undefined `Y_k(q)` and an elimination left implicit in Lemma Q; and the
  claim that the probe 'cannot reach beyond 10/3', which is a limit of the present method, not of the probe. Its programs
  confirm the computer-assisted extension to `3.3315` (the same component counts at every level `k ≤ 19` at
  `r = 0.3001611`), and it pointed out that levels up to 6 already give `1106/333 ≈ 3.3213`.
- **The limit at 10/3.** For every `k`, `c_k = c*_N + ρ^k/5 − 5^{k−1}(2 − i)` lies in `S_N^(3/10)` with
  `min ‖ξ‖ = 3/10` exactly and far from all type points; I proved this for every `k` (it only uses
  `(2 + i)^{2k+1} ≡ 2 + i (mod 5)`), which the agents had checked for `k ≤ 10`. So below `r = 3/10` a third, 5-adic,
  type appears; on a whole field plane the places above 5 split in `F(i)` and should exclude it, but the method would
  have to include it. The thresholds `r0(5^k)` (17/56 for `k ≤ 4`, then 333/1106, 3303/10981, …, 0.30016093 at
  `k = 17`) suggest `r0 → 3/10`, which would give `χ_c ∉ (3, 10/3)`.
- **Paper.** Section 9 of `papers/three-colours/` gives the complete proof of the first statement (Lemmas 8–11,
  Proposition 6) and the computer-assisted step; Theorem D is stated in the introduction and the abstract.
- **Second referee (Section 9).** A third agent checked every step of Section 9 by hand and with a third
  implementation (`probe/indep2/`, sharing no code with the other two): correct, and the first statement is a complete
  proof by hand. It found one false sentence of mine (the interval `[θ, 1 − θ]` is wider than `[1/3, 2/3]`, not
  narrower), an ambiguous notation (`Y_{k−1}` at level `N/5` versus `N`; the hexagon is not centrally symmetric, so
  the level matters; now `Y^N_m`), small gaps (the conjugation relation `η_j(ε̄) = conj(η_{−j}(ε))`, the relation
  `η_{j−1} = iη_j` behind the monotonicity of the thresholds, 'least' → 'infimum'), and an overstatement in the
  abstract and the introduction, which said 'never in (3, 3.3315]' without saying that this needs the
  computer-assisted step. All fixed. Its programs reproduce every number in Section 9, including the component
  counts at every level `k ≤ 19` at `θ* = 0.3001611` and the thresholds for `k ≤ 22`.
- **Correction.** `data/number_fields/circular/probe/torsion_260.txt` said that no torsion character of `ℤ[1/5][i]`
  of order up to 260 has `κ ≥ 0.29` on the rotations `iᵃρʲ`; the probe's README repeated it. Both were wrong: the
  same program, rerun with the arguments `260 0.29`, finds order 41 (and its multiples) with `κ = 12/41 ≈ 0.2927`
  at `c = (12 + 12i)/41`. Found by a research agent; the file and the README are corrected. Theorem D does not use
  it.

## `χ_c(ℚ(√59)²) > 7/2` (4 October, morning)

- The MIP had given `κ ≈ 0.2638 < 2/7` for the 70 vectors `G_25{1, u_n, ū_n : n = 1, 7, 19}` over `ℚ(√59)`. An exact
  certificate at `P/Q = 53/15` (127 181 nodes, 105 761 leaves, 73 minutes; a run at `18/5`, with less margin, was
  stopped as redundant) is accepted by both checkers (`check_open.py`, 9 minutes; `check_open_indep.py`, which
  rebuilds `U` from `d`, 23 s). So `χ_c(ℚ(√59)²) ≥ 53/15 > 7/2` while `χ(ℚ(√59)²) = 4` (Theorem 1 and the inert place
  above 2): `ℚ(√11)` and `ℚ(√59)` have the same chromatic number and different circular chromatic numbers
  (`notes/circular_planes.md`, Proposition C6; paper, Proposition 4).

## Every circular value below 4 (4 October, morning)

- **Theorems E and F** (`notes/circular_planes.md` §6, `papers/three-colours/` Section 10). If `χ(F²) ≥ 4`, then
  `χ_c(F²) ≥ 7/2` (Theorem E, sharp by Theorem C). More precisely, if `F²` maps to `K_{p/q}` with `p/q < 4`, then (a)
  or (b) of Theorem B holds, or some place of `F` above 7 has residue degree 1 (Theorem F). So `χ_c(F²)` is 2, 3,
  `7/2` or at least 4 for every number field, decided by the places above 2, 3 and 7: the circular local–global
  question of the earlier Question 1, answered. Examples: `χ_c(ℚ(√23)²) = χ_c(ℚ(√71)²) = 7/2`, `χ_c(ℚ(√59)²) = 4`,
  `χ_c(ℚ(√47)²) ≥ 4`; for squarefree `d ≡ 11 (mod 12)`, `χ_c(ℚ(√d)²) = 7/2` if `(d/7) ≠ −1` and `≥ 4` otherwise.
- **How.** The one-prime probe cannot pass `3/10`: there it has characters whose types need unbounded denominators
  (a 'glue' at any position), and below it torsion characters of orders 41 and 76. A research agent added one rational
  rotation with another prime, `σ = (5 + 12i)/13`. On the window `G(1, 1) = {iᵃρʲσˡ : |j|, |l| ≤ 1}` (modulus 65), an
  exact computation shows that above `2/7` every point has the strip indices of a type point c or q; the only other
  components at `7/25` are the 8 of the 7-adic colourings, with least margin exactly `2/7` (Proposition E1: a Farkas
  tree over all 65² cells and three-term dual certificates). By hand, two consecutive digits of the probe at any level
  then come from one window, so the digit word is pure and the probe has only the types c and q at every level
  (Lemma E2); the proof of Theorem B does the rest. For Theorem F the window `G(2, 1)` (modulus 325) leaves, above
  `1/4`, the types c, q and the 7-adic type (Proposition F1; the 16 other components are 2-adic, with least margin
  exactly `1/4`), and compactness at 2, 3 and 7 with the analogues of Lemmas B2–B5 at 7 gives a place above 7 of
  residue degree 1 (Lemmas F2–F7; Lemma F7 uses the Weil bound of Proposition C3).
- **Referees.** One agent refereed Theorem E, another Theorem F, each with two exact methods of its own (Theorem E:
  clipping cell by cell, enumeration of all 1 734 260 vertices of the line arrangement, exact primal and dual LP for
  the 13 components, and Lemma E2's conclusion tested exactly up to `k = 7`; Theorem F: vertex enumeration in C with
  128-bit integers rechecked with fractions, and lifting by rows). Both: proved, no error. Their corrections, all
  applied: which strip indices a cell fixes; the digits of a point of the window defined explicitly; why components
  are index vectors; the torsion orders (the list 82, 123, … were multiples of 41 and 76, counted again); the 180
  extra components of the 'cross' are counted just above `2/7` (228 was the count at `7/25`); `χ(ℚ(√59)²) ≤ 4`
  explained (`√59 ∈ ℚ₂(√3)`, and `ℚ₂(√3, i)` is unramified over `ℚ₂(√3)` with residue field `𝔽₄`); in Lemma F5 the
  other places take values in `ℤ₄₉` and `𝒜₇ + ℤ₄₉ = 𝒜₇`; `ζ_j` fixed as a representative; strip indices at the 7-points
  are floors; `i ∉ F` stated in Lemma F3. The referee of Theorem F also noted that Theorem E follows from the window
  modulo 325 as well, so it has two computer-assisted proofs.
- **Checks here.** I reran the three checkers of the agent (about a second, and 30 s for the window modulo 325), the
  referees' programs, and every generator of `twoprime/`: all stored outputs reproduce exactly, the two certificate
  trees byte for byte, except that the last three lines of `seven_patterns.txt` came from checks missing from the
  stored `seven_patterns.py`; I wrote them again (the referee's `f49_and_digits.py` checks the same facts). New tests:
  `tests/test_two_primes.py` (14 tests, one slow), including rejection of corrupted certificates.
- **Paper.** Section 10 (Proposition 8, Lemmas 12–19, Proposition 9) with complete proofs; Theorem D now states only
  the bound by hand, `56/17`, and its computer-assisted extension to `3.3315` is a remark; abstract, introduction and
  questions updated (21 pages). Section 10 has not been refereed in its form in the paper yet. The paper's title, and
  whether the circular results should form a separate paper, are for Sergi to decide.
- **Stopped.** The exact certificate for `ℚ(√23)` at `7/2` (422 430 nodes after 4 h 20 min) was stopped as
  redundant: Theorem F gives `χ_c(ℚ(√23)²) = 7/2`.
- **Third referee (Section 10 of the paper).** A separate agent read Section 10 as written, with programs of its own
  (exact clipping of both windows, the exact lifting of `S^θ(k, 1)` to the levels `k = 6` and `12`, the facts at 7,
  and an automaton for the overlap argument): no error in a proof. Corrections, all applied: two sentences about the
  7-adic characters were false as written (the character is `a ↦ Re(ē ã)` with `ã` a Gaussian integer congruent to
  `a` modulo 7, not `Re(ē a)`; and these characters are not those of points of `ℂ` on all of `ℚ(i)` — the bound
  `2/7` is still optimal for every finite set of rotations, by a point `Dd(s + ti)/7`); Lemma 14 quoted from Lemma 12
  a bound `|x| < 0.23` that fails near `θ = 1/4` (explicit counterexample at `k = 6`; the lemma has its own bound);
  Theorem F used Theorem E, so it rested on both propositions, and the claim that the window modulo 325 also gives
  Theorem E needed upper bounds that no stored certificate covered. I added them: eight dual certificates of value
  `2/7` for the vectors of family 7 there (`cert_K2M1_seven.txt`, found by an exact search among the active margins and
  checked by `verify_seven_K2M1.py`, which shares no code with the generator and rejects a corrupted copy). They use
  margins at `ρ^{−2}σˡ`, so they are not those of the window modulo 65. Now Theorem F rests on Proposition 9 alone and
  Theorem E on either proposition. Smaller gaps closed: why 18 (or 30) functionals determine all strip indices, the
  alignment of the 7-adic windows, compactness behind "`χ_c = 4` iff `χ = 4`", and notation clashes. The referee's programs are in `twoprime/indep_S10/` and are rerun by
  `tests/test_two_primes.py` (16 tests, one slow).
- **Local fields and a local–global form** (paper Corollary 6, note Corollary F8). For a finite extension `K` of
  `ℚ_p`, `χ_c(K²)` is 2 (`p = 2`, `K(i)/K` ramified), 3 (`p = 3`, residue degree 1), `7/2` (`p = 7`, residue degree 1)
  or at least 4 (the Krasner construction of the corollary on local fields, with `ℚ₇` added, gives a number field
  inside `K` where (a), (b) and (7) fail). So `min(χ_c(F²), 4) = min(4, min_v χ_c(F_v²))` for every number field.
  Examples: `χ_c(ℚ₁₉²)`, `χ_c(ℚ(√47)²)` and `χ_c(ℚ(√5, √7)²)` lie in `[4, 19/4]`; if `χ(ℚ(√47)²) = 5`, its circular
  chromatic number is not an integer. For real quadratic fields `χ_c` is now known except when `d ≡ 23 (mod 24)` and
  `(d/7) = −1` (`d = 47, 143, 167, 215, …`), where `χ_c ≥ 4` and `χ_c = 4` iff `χ = 4`; for `d ≡ 11 (mod 24)` with
  `(d/7) = −1` (59, 83, 131, …) the place above 2 gives `χ = χ_c = 4`.
- **A measurement.** The 76-vertex graph of `χ(ℚ(√11)²) = 4` has `χ_c = 16/5` by SAT (CaDiCaL through pysat,
  colourings checked, the refutations not certified), far below `7/2`; the stored graphs for `d = 47, 59, 131, 251`
  all map to `K_{7/2}`. The question whether some finite subgraph of `ℚ(√11)²` has `χ_c = 7/2` stays open (answered,
  without an explicit graph, in the next section).

## Finite witnesses below 4 (4 October, late morning)

- **Corollary** (paper Corollary 7, note Corollary F11, renumbered F12 in the next section). If `χ_c(F²) < 4`, some finite subgraph of `F²` has circular
  chromatic number `χ_c(F²)`. This answers the question left open in the morning (whether `7/2` is attained in
  `ℚ(√11)²`). The proof is not constructive:
  - *Tight cycles.* For a finite graph, if every homomorphism to `K_{p/q}` has a tight cycle (a directed cycle of
    edges with colour difference exactly `q`), then `χ_c = p/q` (Guichard 1993; Zhu's survey; the direction we use
    is proved in four lines by rounding an optimal circular colouring). With compactness it suffices that every
    homomorphism of `F²` to `K_{p/q}` has a tight cycle.
  - *Winding.* In the proof of Theorem W⁺ the lifted colour differences satisfy a square identity (`p < 4q`), so the
    total lift of a closed walk does not depend on its starting point, and its mean over an invariant mean is the sum
    of the averaged lifts `a(s)`. If a positive integer relation `Σ n_i u_i = 0` holds among steps with `a(u_i) = q`,
    every such walk is tight at every step.
  - *At 7/2.* The averaged character of a homomorphism without tight cycles keeps `G(k, 1)V` in `[2/7, 5/7]`. By
    Proposition 9 at `θ = 2/7` every window has type c, q or 7. A window of type 7 is impossible: its dual certificate
    of value `2/7` (the eight certificates added after the third referee's report) has three positive multipliers, so
    by complementary slackness its three margins are exactly `2/7`, and the cancellation of their linear parts is a
    positive integer relation among tight unit vectors (multiplicities `63, 52, 25` or `13, 14, 15`, closed walks of
    length 140 or 42). So all windows have type c or q, and Lemmas 14, 15, 4 and the proof of Theorem B give (a) or
    (b), which fail.
  - *At 3.* A window of type q has values exactly `1/3` or `2/3`, and the tight rotations of `G_5` contain a relation
    with multiplicities `3, 4, 5`; so all windows have type c, which gives (a).
  - `twoprime/tight_walks.py` checks the finite facts; `tests/test_two_primes.py` reruns it.
  - *Referee.* A separate agent checked the draft with its own exact programs (`twoprime/indep_FW/`): the two lemmas
    on 291 small graphs and 766 tight relations, the certificates and relations with conventions derived from
    scratch, and its own clipping of `S^(2/7)(2, 1)` (13 components; the eight of family 7 are single points).
    Verdict: correct with gaps, no mathematical error. Applied: the positivity of the multipliers is now stated in
    Proposition 9; the type-7 windows are excluded one by one before the overlap argument of Lemma 14 is used; the
    proof of Lemma B2 (not its statement) is cited; the existence of a homomorphism to `K_{7/2}` (Proposition 3) is
    said; Lemma A no longer assumes that the infimum is attained; notation and wording.
- **A false sentence corrected.** The paper said, after the proof of Theorem C, that we know no finite unit-distance
  graph with circular chromatic number exactly `7/2`. The Moser spindle is one: it maps to `K_{7/2}` (colours
  `0, 2, 4, 6, 3, 5, 1`) and has `χ = 4`, and a graph on 7 vertices has `χ_c = p/q` with `p ≤ 7`. It lies over
  `ℚ(√3, √11)`, whose plane has `χ_c ≥ 4` by Theorem F, and it has unit triangles, which `ℚ(√11)²` has not. The
  sentence now refers to finite subgraphs of `ℚ(√11)²`.
- **Measurements (SAT, not certified).** The union of the nine images of the 76-vertex graph under `ρʲσˡ`,
  `|j|, |l| ≤ 1` (628 vertices, 1 506 edges) maps to `K_{13/4}` and not to `K_{16/5}`; a lazy search (a `(7, 2)`-colouring
  whose tight digraph is acyclic, cycles forbidden one by one) finds such a colouring after 40 rounds. Explicit
  witnesses for `7/2` are probably large; their size is a question of the paper.

## Finite witnesses: a simpler proof, and a general lemma (4 October, midday)

- **Lemma** (paper Lemma 22, note Lemma F11, winding paper Section 7, Corollary 16). For an abelian group `Γ` and a
  finite `S = −S` with `2 < χ_c(Cay(Γ, S)) = p/q < 4`, every homomorphism to `K_{p/q}` has a tight cycle, so some
  finite subgraph has `χ_c = p/q`. Proof: the averaged character `ξ` of a homomorphism (Theorem W⁺) is optimal, as
  `κ(S) = q/p`; if its tight elements had no nonnegative relation, Gordan's theorem would give a homomorphism
  `h : Γ → ℝ` positive on them, and `ξ + εh` would keep the finite `S` strictly inside `(q/p, 1 − q/p)`, so
  `κ(S) > q/p`. So a relation exists, the walk along it winds by exactly `q` per step at every start, and compactness
  with the easy half of Guichard's lemma gives the finite subgraph.
- **A simpler proof of Corollary 7.** For a field with `χ_c(F²) = 7/2`, the compactness argument of Lemma B2 gives a
  finite `V_0` for which no `β` of types c and q exists; with `U_0 = G(k, 1)V_0`, the proof of Theorem F's Lemma 15
  (for `θ > 2/7`) gives `κ(U_0) ≤ 2/7`, and the 7-adic colouring gives `κ(U_0) ≥ 2/7`. So
  `χ_c(Cay(ℤU_0, U_0)) = 7/2` and the lemma applies. The same with `G_N V_0` for the value 3. This replaces the
  argument through the certificates of value `2/7` (which stays correct; `tight_walks.py` keeps its checks as
  consistency checks). For `ℚ(√11)` and `ℚ(√35)` the 140 vectors of Theorem C already have `κ = 2/7`, so a finite
  witness lies in the Cayley graph of these explicit vectors.
- **Referee.** A separate agent checked the lemma and the new proof with programs of its own
  (`twoprime/indep_FW2/`): exact `κ(S)` by vertex enumeration on 115 random finite sets in `ℤ`, `ℤ²` and `ℤ × ℤ/m`
  with `2 < χ_c < 4` (all 409 optimal characters have a nonnegative relation among their tight elements; as a
  control, most non-optimal ones do not); SAT on finite pieces of 13 such Cayley graphs, all with finite witnesses
  (for instance `{0, …, 18}` for the distances 3, 4, 9, 12, with `χ_c = 7/2`); 244 random periodic homomorphisms; the
  radii of Lemma 9 (`sup r_θ = √10/14 < 0.23` on `(2/7, 1/3]`); and the 7-adic characters on the 140 vectors of
  Theorem C. Verdict: correct, minor gaps; all applied (the compactness argument written into the lemma, `κ(S)` and
  `χ_c = 1/κ(S)` cited from the winding paper, `a(−s) = p − a(s)` stated, the choice of `θ` and `k`, `i ∉ F`, the
  value 2, printed numbers). A brief literature search found no earlier statement of the lemma.
- **Explicit witnesses** stay open; see the addendum below.
- **Explicit witnesses: a first look.** In the Cayley graph of the 140 vectors of Theorem C, the ball of radius 1 is
  a star (141 vertices, 140 edges: no two of the vectors are at distance 1, as `ℚ(√11)²` has no unit triangle) and
  the ball of radius 2 has 9 941 vertices and only 19 816 unit-distance edges; it has a `(7, 2)`-colouring with an
  acyclic tight digraph (found at once), so `χ_c < 7/2` there. The tight walks of the proof (length 42 or 140) need
  balls of radius about 4, with millions of points, so explicit witnesses are probably large.

## A full reading of the paper (4 October, afternoon)

A separate agent read all of `papers/three-colours/` (24 pages at the time), checked every proof and reran every
quoted number from the stored programs. Verdict: minor revision, no mathematical error in a proof; 33 findings, all
applied.

- **Lemma 13 by hand.** The facts about `A′₇ ⊂ 𝔽₄₉` had been checked only by two programs, although the paper said
  that everything but Propositions 8 and 9 was by hand. They now have a short proof: `Re(ēz) = ax + by`, the values
  of a linear form on the conic `x² + y² = 1` are the `t` with `eē − t²` zero or a square, so `e ∈ A′₇` iff
  `eē = −1`; a line meets that conic in at most two points; and `ρ̃² ≡ −i (mod 7)` gives `ζ_{j+2} = −iζ_j`, so two
  digits computed by hand give the whole period-8 pattern. The theorems of the paper were not affected.
- **Three false sentences.** "For `d = 47` we know no more than `χ_c ≥ 4`" (we know `4 ≤ χ_c ≤ 19/4`, by the place
  above 19); "for quadratic fields Corollary 2 is contained in [FC]" (only real ones; `ℚ(√−73)` is split above 2
  and 3); "locally constant colourings of one completion give no upper bound below 4 other than 2, 3 and `7/2`"
  (literally false; the correct statement is that the best such bound below 4 is 2, 3 or `7/2`).
- **The radius-2 ball, exactly.** The addendum above said only `χ_c < 7/2` there. In fact the ball of radius 2 in
  the Cayley graph of the 140 vectors (9 941 points, 19 600 edges) is bipartite, and the unit-distance graph it
  induces (216 more edges) has `χ_c = 5/2`: a 5-cycle, no triangle, and a homomorphism to `K_{5/2}`
  (`twoprime/finite_ball.py`, 3 seconds, exact). The union of the nine rotated copies of the 76-vertex graph has
  1 494 edges as a union and 1 506 with all unit-distance pairs; the SAT runs used the latter.
- **Credit and wording.** `χ(ℝ²) ≤ 7` is Isbell's; the 2-colouring at a ramified place above 2 is
  `[MM, Theorem A′]` and `[TC, Proposition 3]`, with earlier special cases (Fischer, Moorhouse, and Johnson, whose
  paper we have not seen); `χ(ℚ(√3, √11)²) = 4` is Fischer's (1994); "referees" became "independent checkers" in the
  paper, as no human has refereed it; the finite-model check of Proposition 5 is claimed only for `ℚ₇` and `ℚ₂₇`, the
  cases deposited in `level2.py`; the lemma on finite connection sets is cited as Corollary 16 of the winding paper.
- **Second check.** A further agent refereed the new proof of Lemma 13 and every new sentence of the diff, with
  programs of its own: the proof is correct, with no gap (68 exhaustive checks, among them all 13 digit sequences at
  level 325 and the injectivity of two consecutive digits). It found one more inaccurate sentence of ours, "the rest of
  the proofs are by hand": Proposition 6 rests on a computation of `κ₁` for the primes `11 ≤ p < 1001` (it serves only
  Corollary 5; Theorem F does not need it); the introduction now says so. Its ten minor points (a leftover symbol,
  which graph the SAT bound on the 628 vertices refers to, the level of `level2.py`, a simpler reason for the residue
  field `𝔽₇` of `ℚ(√2, √7)`, the citation for `ℚ(√3, √11)`, which lies in both families, the order of two references,
  and clarifications in the proof of Lemma 13) are applied.

## A full reading of the winding paper (4 October, afternoon)

A separate agent read all of `papers/winding/`, reran every certificate of Theorem 12 with the stored checker and
with a checker of its own, tested Theorem 1 on 400 random finite abelian Cayley graphs at ten values of `p/q < 4`
(no mismatch; the expected failures at 4, 9/2 and 5), rechecked the distance-graph classifications, Lemma 10 and the
example `{3, 4, 9, 12}`, read the cited sources it could fetch and the Lean statements. Verdict: no false theorem
and no broken proof; Theorem 1 holds in both directions for every abelian group. Applied:

- **An internal contradiction.** Question 14 still asked whether `χ(ℚ(√d)²) ≥ 4` for every `d ≡ 11 (mod 12)`,
  which `papers/four-colours/` proves (and Lean checks). It now asks the four-colour local–global question.
- **A false sentence.** "This wind does not change under homotopy" is false for the raw sum of the lifts: a
  backtrack adds `p`. It is invariant under exchanging two steps (a 4-cycle has wind 2); the argument for groups of
  exponent 4 now uses the normalised wind `(2Σδ − p·length)/p`, which is also invariant under backtracks. No proof
  of the paper used the false form.
- **A missing step.** A locally constant colouring at a place gives a character only after one notes that the unit
  vectors are integral there (the place of `L` above it is unique when `i ∉ F_v`); now written.
- **Literature.** Wrochna and Matsushita (walks modulo 4-cycles), Gao–Jackson–Krohne–Seward (the winding of
  3-colourings of `ℤ²`), Heuberger (circulants), Gujgiczer–Naserasr–S–Taruni, Ryabchenko (the case of `ℤ^d` of the
  affine automorphism theorem), Berger and Robinson (aperiodic tilings), Youngs (projective quadrangulations) and Day
  (invariant means); every reference was checked against its publisher or arXiv page. Katznelson (2001) is still
  unread (not open access; its abstract concerns lacunary sequences).
- **Self-contained Theorem 12.** The 5-colouring of the plane over `𝔽₁₁` used for `ℚ(√143)` is now printed in the
  proof (eleven words of eleven digits, checked on its 726 edges).
- Smaller points: `ℕ = {1, 2, …}`, the empty connection set, the formalised statements of the Liu corollary, the
  local Lean check, the definition of tight arcs for any graph, the finite witness for `{3, 4, 9, 12}` (`χ_c = 7/2`
  is rigorous, only the witness rests on SAT), the input model of the decision procedure, the bibliography (the
  pages of de Bruijn–Erdős, 371–373, also corrected in two other papers).

A second reading of the changes (a fresh agent, diffing the revised source against the version read above) found no
error and one gap, now closed: the exponent-4 argument of Krebs and Sankar needs their homotopy move, which replaces
two consecutive steps `s, t` by any `s′, t′ ∈ S` with `s + t = s′ + t′` (for exponent 4 they use `(s, s) → (−s, −s)`),
and exchanges with backtracks alone do not suffice (in `ℤ/4` with `S = {±1, 2}` the odd closed walk `(1, 1, 2)` has
no trivial power under them). The normalised wind is invariant under the general move by the argument of Step 1 (both
sums lie in `[2q, 2p − 2q]` and agree modulo `p`); the sentence now says so. Smaller points applied: Question 14 says
that for `ℚ(√47)` it is not known whether the places above 11 and 19 give locally constant 4-colourings (which
removes an apparent conflict with "`ℚ(√167)` is the first admissible field") and assumes `i ∉ F`; Ryabchenko's
theorem is the case `ℤ^d` (with torsion it fails: `K_n` has non-affine automorphisms), and Morris, Morris and
Verret extend it to torsion-free nilpotent groups; `d ≡ 0 (mod 7)` is formalised too
(`QuadraticPlanes.colorable_four_ramified`); "finite place", and why a locally constant colouring is constant on the
cosets of some `π^k O_w`; the Lean form of the answer to Question 3 of Glasscock, Koutsogiannis and Richter colours
`{0, 1, 2, …}`, equivalent by a shift; wording. The certificate for the 28 vectors of `min_83_510.json` was
regenerated (`certify_w2.py`, 692 s: 24 relations, 98 300 nodes, 79 686 leaves), accepted by `check_w.py`, and is
now stored as `data/quadratic_planes/winding/cert_83_510_min28.json.gz` and checked by the slow tests; the paper
cites it instead of "checked but not kept". The PDF is rebuilt (12 pages, no warnings).

## An explicit finite witness for `χ_c(ℚ(√11)²) = 7/2` (4 October, afternoon)

Corollary 7 of `papers/three-colours/` (F12 in the note) says that some finite unit-distance graph over `ℚ(√11)` has
circular chromatic number `7/2`, by compactness and with no bound on its size; the 76-vertex graph has `χ_c = 16/5`
(SAT), the 628-vertex union of nine rotated copies stays at most `13/4`, and the ball of radius 2 in the Cayley graph
of the 140 vectors of Theorem C has `χ_c = 5/2`. A separate search (a cloud session; branch
`claude/finite-witness-share`) tried iterated Minkowski sums of the 76-vertex graph with lazy SAT (tight cycles added
on demand) and found that the first sum already works: with `A` the vertex set of the 76-vertex graph, the
unit-distance graph `H` on `A + A` (2 237 points with denominator 30, all 11 300 unit pairs) maps to `K_{7/2}` by a
7-adic colouring, and every `(7, 2)`-colouring of `H` has a tight cycle among 180 listed cycles of lengths 14, 21, 28,
35 and 42 (multiples of 7, as they must be: a tight cycle of length `m` winds `2m/7` times). By Lemma 20 of the paper
(the easy half of Guichard's characterisation), `χ_c(H) = 7/2`.

Checked here before anything was claimed. The search's own checker reruns the exact checks and `drat-trim` on its
stored DRAT proof: VERIFIED (1 minute). A second checker written here from the file format alone, sharing no code,
rebuilds `A + A` from `q11.json`, recomputes every unit pair from the 108 unit vectors with denominator 30 (all 11 300
are edges, none missing), checks the colouring and the cycles, and writes the formula with its own variable layout;
`kissat` refutes it in 57 s with a new DRAT proof, `drat-trim` verifies that proof (595 s) and converts it to LRAT,
and `cake_lpr`, the formally verified checker, accepts the LRAT proof (13 s). So the lower bound rests on two
independent encodings and proofs, one of them checked by a verified checker. The search continues, looking for a
smaller witness inside `H`. Files: `data/number_fields/circular/finite_witness/` (the witness, the first formula and
its proof, both checkers, `verification.txt`); tests: `tests/test_two_primes.py::test_finite_witness_q11` and the slow
`test_finite_witness_q11_proof`. The paper now gives the witness in Section 10 and mentions it in the introduction,
after Theorem C and in Question 3 ("How small can it be?").

## A full reading of the four-colours and quadratic-planes drafts (4 October, evening)

A separate agent read `papers/four-colours/` and `papers/quadratic-planes/` in full, checked every step of Theorem 1,
Corollaries 2 and 3, Theorem 4, Lemmas 5–10 and Proposition 9 of the first by hand and with exact programs of its
own (`P₁, …, P₄` with 12, 20, 28 and 36 vertices and the stated areas; `S_N` from its definition for `N ≤ 625`; the
infeasibility of both cases; the large-`N` criterion for the 191 squarefree `d ≡ 11 (mod 24)` below 5000), and
every graph, number and claim of the second against the data (distinct points, all unit pairs, no triangle, the
colourings, every formula equal to `Φ(G)`; CaDiCaL refutes all 27 formulas). **No error in a proof.** Findings, all
applied after checking them here:

- **The sharpness remark was false for large `k`.** For `d ≡ 23 (mod 24)` the bound `d < 21N/5` is sharp for
  `k ≤ 5`: then the conditions at `ρ^{±1}` are the binding ones, so `c*_N/d ∈ P_k` when `d ≥ 21N/5`, which gives a
  character with all types c. At `k = 6`, `(1 − i)ρ⁶ = (1457 − 22049i)/15625`, and for `N = 5⁶` the referee's exact
  decision (all type choices, all lattice points, given Proposition 9) finds no character for the 22 values
  `65 639 ≤ d ≤ 66 143` with `d ≡ 23 (mod 24)`; the first feasible value is `66 167`. Rerun here
  (`family/fc_case23.py`, 4 s, stored output and a test), with the maximum of `|⟨1 + i, ν⟩|` over the normals
  recomputed exactly for `k ≤ 8` (`7/5` up to `k = 5`, `22049/15625` from `k = 6`). The remark, the note, the README
  and `family/README.txt` now say "sharp for `k ≤ 5`, not for `k ≥ 6`". No theorem used it.
- **Counts and citations.** "26 fields" with explicit graphs is 27 (also on the front page); Moorhouse's Theorem
  8.1 combines his bounds at 3 and 7 with his Lemma 8.4 and excludes `d ≡ 47, 59, 83 (mod 84)`; Davies,
  de Bruijn–Erdős, Exoo–Ismailescu and Isbell are now cited where used; the range of primes covered by the graphs
  is stated correctly; the Lean constants and files are described as they are (`exact3` assumes `N > 2Σ|m_j|` for
  values `N/6·E + x` with `|x| ≤ 1/4`; `χ(ℚ₂²) = 2` and `χ(ℚ₃²) = 3` are in `lean/PadicPlanes.lean`).
- **The checks section.** In case (1) the certificates use the `N` the proof needs (an independent check), not a
  smaller one; only case (2) uses a smaller `N`. "Two independent checkers": the second, an integer-only checker,
  was not in the repository. The winding referee's checker, written from the certificate format alone, is now
  `data/quadratic_planes/winding/check_w_indep.py` (its `assert`s replaced by explicit errors, and integer types
  checked); it accepts all 26 stored certificates (`check_w_indep.out`) and rejects six kinds of corruption, with
  and without `python -O`; tests in `tests/test_winding_family.py`.
- **The quadratic-planes draft.** A false explanatory claim (that for `d = 83` a direction with 3 in its denominator
  also has 7, 11, 17 or 31 there; `(29/54, 5√83/54)` has denominator `2 · 3³`) is replaced by what was used and holds:
  no vector of `U₁₂₃₀` has 3 in its reduced denominator (checked here). The Hoffman remark now uses the exact least
  eigenvalue at 23 and 31 (ratios 0.2491 and 0.249997), as the bound `2√p` gives only 0.2855 and 0.2582 there. Dated
  remarks record what the later drafts proved (Theorem 1 of the four-colours draft answers two of its open
  questions; the winding draft settles 83, 107, 143, 203), and the `ℚ(√47)` question cites `4 ≤ χ_c ≤ 19/4`. Smaller
  points: Fischer's Theorem 10 covers 491 and 851 too, the title of MildlyMeticulous's repository, the date.
- **Repository pointers.** The public `main` branch and the archived release predate both drafts; their references
  now say that the cited files are on the branch `claude/quadratic-planes` (pull request 35), as the three-colours
  draft already did.

Not done: the referee's completion of the remark "one vector cannot replace `u₁` and `u_n`" (an argument that
`G_N ∪ G_N v ∪ G_N v̄` always has a character) was not checked here; the remark now states only what it shows, that
the argument of Section 4 does not extend.

## Smaller witnesses for `χ_c = 7/2`, and the first over other fields (4 October, evening)

The search for a witness inside `A + A` (2 237 vertices) was replaced by a *colouring-guided growth* with lazy SAT
(`data/number_fields/circular/finite_witness/grow.py`). Start from `A`, the vertex set of the 4-chromatic graph of
`data/quadratic_planes/q<d>.json`. Ask CaDiCaL for a `(7, 2)`-colouring in which every listed directed cycle has a
non-tight arc. If the colouring has tight cycles, list them (a shortest one through a vertex of each nontrivial strong
component of the tight digraph) and ask again. If its tight digraph is acyclic, the graph grows: among the points
`x + u` (`x` a vertex, `u` a unit vector with the same denominator), add those whose neighbours leave no colour (every
colour `k` has a neighbour `y` with `k − c(y) ∈ {0, ±1} mod 7`), most neighbours first, at most 200 a round. When no
such colouring exists, every `(7, 2)`-colouring has a tight listed cycle, and the graph is a witness by Lemma 20 (it
always has a `(7, 2)`-colouring, written out at the end). Over `ℚ(√11)` this stops after 52 rounds, in 15 seconds, at
653 vertices (2 528 edges, 32 cycles of lengths 7, 14 and 21). `minimise.py` then deletes vertices, lowest degree
first, while the formula stays unsatisfiable (one selector literal per vertex in an incremental CaDiCaL, dropping at
once every vertex outside the unsat core, and listing the tight cycles it meets); no call reached its conflict budget,
so every vertex left is needed: 170 vertices and 468 edges. `critical.py` stores, for every vertex `v`, a
`(7, 2)`-colouring of `H − v` with an acyclic tight digraph, so `χ_c(H − v) < 7/2` (perturb the colours along a
topological order of the tight digraph: the other half of Guichard's characterisation), and `check_critical.py`
checks them: the witness is vertex-critical.

The same growth, unchanged, works over other fields where Theorem F gives `χ_c = 7/2`: from the 71-vertex graph over
`ℚ(√455)` it stops after 71 rounds at 959 vertices (deleted down to 175 vertices, 434 edges), and from the 96-vertex
graph over `ℚ(√191)` after 89 rounds at 3 258 vertices (deleted down to 293 vertices, 803 edges); both are
vertex-critical. Over `ℚ(√935)`, `ℚ(√239)` and `ℚ(√431)` it reached the cap of 12 000 points without a witness;
`ℚ(√23)`, `ℚ(√35)`, `ℚ(√71)` and `ℚ(√179)` are still growing. The relation-space MIP of `kapparel.py` (SCIP; a guide,
not a proof) finds no character with all values in `[0.2858, 0.7142]` on the unit sets used here (`d/D` = 11/30,
23/156, 35/390, 71/120, 95/480, 119/240, 155/510, 179/390, 191/240, 239/480, 263/1020, 359/600, 431/600, 455/780,
911/1560, 935/1020), consistent with `κ(U_D) = 2/7`, which a witness inside `Cay(ℤU_D, U_D)` needs.

Certified before anything was claimed, for every witness kept: `check_witness.py` (the first checker, now reading
`d` from the file) and `verify_independent.py` (the second, now reading `d` and the denominator from the file) accept
the graph, every unit pair an edge, the colouring and the cycles; `kissat` refutes both encodings, `drat-trim`
verifies both proofs, and `cake_lpr` accepts the LRAT form of the second (`verification.txt`). The minimal witnesses
are harder for the solver than the graphs they came from: without symmetry breaking `kissat` needed 7 minutes and a
250 MB proof for the 170-vertex formula (53 s for the 653-vertex one). Both checkers now accept an optional
`fixed_vertex`, whose colour the formula fixes to 0 (rotating the colours keeps a `(7, 2)`-colouring and all its
colour differences, so nothing is lost); with a vertex of largest degree fixed, the proofs are about ten times
shorter (the stored core proofs: 3.9, 3.2 and 0.5 MB compressed). The 170- and 175-vertex formulas were also refuted
and checked without the fixed vertex, in both encodings, and the grown graphs before deletion (653, 959 and 3 258
vertices) in the second encoding. `grow.py`, `minimise.py` and `critical.py` reproduce the stored `ℚ(√455)` witness
and its certificates exactly (python-sat 1.9, CaDiCaL 1.5.3), and `grow.py` the 653-vertex graph over `ℚ(√11)`.

Also tried, not results: `A + A` with lazy SAT for the other fields gave acyclic colourings at once for most of them
(the `A + A` graph of `ℚ(√179)`, 24 643 points, gave a formula that `kissat` was still refuting after 50 minutes when
its DRAT proof reached 1.3 GB and was stopped for disk). A `(4, 1)` version of the growth over `ℚ(√59)`, where
`χ_c = 4` (Question 3 of the paper: is the value attained by a finite subgraph?), stopped at its 100-minute limit
with 30 546 listed tight 4-colour cycles at 4 361 points, without an answer. By compactness, `χ_c(F²) = 4` (with
`χ(F²) = 4`) is attained by a finite subgraph if and only if every 4-colouring of `F²` has a tight cycle (a directed
cycle along which the colour increases by 1 mod 4): if none has one, every finite subgraph has `χ_c < 4` by the
perturbation argument; if all have one, finitely many cycles serve all colourings, and a finite subgraph containing
them on which no 4-colouring avoids them exists. The 2-adic 4-colourings of `ℚ(√59)²` (residues in `𝔽₄`) do have
tight cycles for every cyclic order of the colours: a unit rhombus whose two directions have suitable distinct
residues in `μ₃`. So they do not decide it. Nor do rhombi alone force the answer on small pieces: the 406-point
4-chromatic graph of `ℚ(√59)` and the ball of radius 2 in the Cayley graph of its 108 unit vectors (5 941 points,
5 724 four-cycles) both have 4-colourings without a tight 4-cycle (SAT, `rhomb4.py`, not stored). The criterion is
now stated after Question 3 of the paper.

Files: `data/number_fields/circular/finite_witness/` (the witnesses, their formulas, proofs and criticality
certificates, both checkers, `check_critical.py`, `grow.py`, `minimise.py`, `critical.py`, `verification.txt`); tests:
`tests/test_two_primes.py` (`test_finite_witness_grown` for the three witnesses, `test_finite_witness_critical_rejects`,
and the slow `test_finite_witness_grown_proof`).

## A nine-point witness for `χ_c = 3` without unit triangles (4 October, night)

When `√3 ∈ F` and `χ_c(F²) = 3`, a unit triangle is a finite witness for Corollary 7 of the three-colours paper.
`ℚ(√7)` is the natural test without triangles: `χ_c(ℚ(√7)²) = 3` (Theorem B and Corollary B6), `√3 ∉ ℚ(√7)`, and
`√7 ∈ ℚ₃`, so a witness there also serves `ℚ₃`. The growth of the previous section, run with `K₃` in place of
`K_{7/2}` (an arc is tight when the colour increases by 1 mod 3; `grow.py ... 3 1`), from 0, the 204 unit vectors with
denominator 160 and two points closing a 5-cycle (207 points, `finite_witness/q7_seed.json`), stops after two growth
rounds at 607 vertices with 7 listed cycles, in a few seconds; deletion (`minimise.py`) leaves nine vertices and
`critical.py` finds all nine certificates. The nine points, translated so that one of them is 0, are `P₀ = (−1, 0)`,
`P₁ = (−(3 + √7)/8, −(5 + √7)/8)`, `P₂ = (1/4, −√7/4)`, `P₃ = (√7/4, 1/4)`, `P₄ = (−1/4, √7/4)`,
`P₅ = ((3 − √7)/8, (√7 − 5)/8)`, `P₆ = (1, 0)`, `P₇ = (0, 0)` and `S = (0, 1)`, and their 13 unit pairs form the
8-cycle `P₀⋯P₇`, the chords `P₀P₄`, `P₁P₅`, `P₂P₆` and the path `P₃SP₇`: the Wagner graph with one chord subdivided
(found by matching against the Wagner graph after contracting the degree-2 vertex). The seed's 5-cycle is
`P₆P₇P₀P₁P₂`.

Why `3`: each of the 84 proper 3-colourings has a tight 6-cycle (three of the four 6-cycles suffice, each in both
directions), so `χ_c = 3` by Lemma 20. A second view needs no tight cycles: a graph with 9 vertices has `χ_c = p/q`
with `p ≤ 9`, the largest such fraction below 3 is `8/3`, and `K_{8/3}` is the Wagner graph itself (`0, 3, 6, 1, 4,
7, 2, 5` is an 8-cycle and difference 4 joins opposite vertices); so `χ_c(H₇) = 3` says that subdividing one chord of
the Wagner graph destroys every homomorphism to the Wagner graph, which a backtracking search confirms. Nine vertices
are the fewest possible in a plane without unit triangles: every triangle-free graph with at most 8 vertices maps to
`K_{8/3}`. `small_triangle_free.py` generates the 4 682 270 triangle-free graphs on 8 labelled vertices (vertex `v`
joined to an independent set of the earlier ones) and searches a homomorphism for the 15 247 maximal ones (the
15 120 that are not bipartite need a search); none fails. Its counts for 3 to 6 vertices (7, 41, 388, 5 789) agree
with a direct enumeration of all graphs.

Checked by enumeration with Python integers (`check_small.py`: points, all unit pairs, all `3⁹` maps, no
homomorphism to `K_{8/3}`, the nine criticality certificates), and the first fact again by a SAT refutation of the
formula in the layout of `check_witness.py` (51 variables, 126 clauses): `kissat` refutes it, `drat-trim` verifies the
proof and `cake_lpr` its LRAT form, for the stored labelling and for the graph as found. A hand proof followed: with
`δ = ±1` the colour step along an arc (mod 3), the sum of `δ` vanishes on the two 4-cycles `Q₀ = P₀P₁P₅P₄` and
`Q₁ = P₁P₂P₆P₅`, is ±3 on the 5-cycle `Z = P₀P₁P₂P₆P₇`, and is 0 or ±6 on each 6-cycle; the 1-chain identity
`2Z = Q₀ + Q₁ + A + B − C` for the three listed 6-cycles `A = P₃P₄P₅P₆P₇S`, `B = P₇P₀P₁P₂P₃S`,
`C = P₀P₇P₆P₂P₃P₄` then forces one of them to have sum ±6, i.e. to be tight (the fourth 6-cycle is `Q₀ + Q₁` and is
never tight). The paper now gives this proof; the identity is a test.

Not a result: seeds made of 0 and the unit vectors of one denominator, which gave the nine points for the value 3, do
not start the growth for `7/2` over `ℚ(√11)` (denominators 30, 90, 150; 108, 180 and 300 unit vectors): the first
`(7, 2)`-colouring leaves every candidate point at least two colours, so `grow.py` stops at once. With three colours
two neighbours of different colours already leave one; with seven, a neighbour excludes only three.

`grow.py`, `minimise.py` and `critical.py` now take any `p/q` (`grow.py ... p q`; the others read `p` and `q` from the
file, `7/2` when absent); for `7/2` they build the same clauses in the same order, and they reproduce the stored
`ℚ(√455)` witness and its certificates exactly, as before. Files: `finite_witness/witness_q7.json.gz`,
`q7_seed.json`, `check_small.py`, `small_triangle_free.py`, `verification.txt`; tests: `test_finite_witness_q7`,
`test_finite_witness_q7_rejects` (four corruptions), `test_finite_witness_q7_found_by_growth`,
`test_small_triangle_free_six` and the slow `test_small_triangle_free_eight`.

## Nine vertices classified, and a referee's report on the `7/2` witnesses (4 October, night)

The nine-point witness over `ℚ(√7)` is not edge-critical: without the chord `P₁P₅` it still has `χ_c = 3`. What is
left, `M`, is the hexagon `P₀P₄P₃P₂P₆P₇` with its three long diagonals subdivided by `P₁`, `P₅`, `S`, and it has a
shorter proof by hand: with `δ = ±1` the colour steps (mod 3), the 5-cycles `Z_k = v_k v_{k+1} v_{k+2} v_{k+3} m_k`
have sums ±3, `Z_{k+1} − Z_k` is a 6-cycle and `Z₀ + Z₃` is the hexagon, so either some 6-cycle `Z_{k+1} − Z_k` has
sum ±6 (tight) or all `Z_k` have the same sum and the hexagon has sum ±6. The paper now gives this proof.

Growth with `K₃` over other real quadratic fields, from 0, the unit vectors of one denominator and a 5-cycle (where
one exists among them; the plain ball seed never starts the growth): `ℚ(√7)` (denominator 80) gives the same nine
points, `ℚ(√31)` (80) a different nine-point witness with 14 edges, `ℚ(√15)` and `ℚ(√39)` witnesses with 22 and 25
vertices after one deletion order. Among 22 fields `d ≤ 43` tried, 5-cycles with these denominators exist only for
`d = 7, 15, 31, 39`, all `≡ 7 (mod 8)`. The `ℚ(√31)` graph contains `H₇` plus one edge between midpoints, which
suggested the classification: `nine_vertices.py` generates the triangle-free graphs on up to 9 vertices up to
isomorphism (1, 2, 3, 7, 14, 38, 107, 410, 1 897, as in OEIS A006785) and tests `χ_c = 3` twice, by the absence of a
homomorphism to `K_{8/3}` and by tight cycles in every 3-colouring; the tests agree everywhere, and exactly three graphs
on 9 vertices have `χ_c = 3`: `M` and `M` with one or two edges between the midpoints (all three would close a
triangle). So two of the three are realised as induced unit-distance graphs, over `ℚ(√7)` and `ℚ(√31)`.

The referee of the three `7/2` witnesses (`finite_witness/indep_W/REPORT.md`) confirmed every claim with programs of
its own and found twelve points of wording and robustness, now applied. One was a real weakness of the checkers: they
used `assert`, which `python -O` removes, so a corrupted witness passed and an unverified proof was followed by the
conclusion; every check is now explicit, and a test runs the checkers with `-O` on corrupted files. The paper now
derives `χ_c = 7/2` over `ℚ(√191)` and `ℚ(√455)` from the witnesses and Proposition 3 alone (no computer-assisted
Proposition 9), describes the second growth rule (points with one colour left, 382 of the 888 points added over
`ℚ(√455)`), and states the perturbation explicitly: if `pos` numbers the `N` vertices along a topological order of the
tight digraph of a `(7, 2)`-colouring `c`, then `N·c + pos` is a `(7N, 2N + 1)`-colouring. The referee's programs and
its report are stored with the witnesses.

## The subdivided hexagon over `ℚ(√7)`, and the value-3 witnesses refereed (4 October, night)

The classification left a question: is `M` itself, and not only `M` with one or two more edges, an induced
unit-distance graph? Without unit triangles the question is only which of the three graphs occur: nine points with
the twelve unit pairs of `M` have no other unit pair except between midpoints (a pair `v_i v_{i+2}` closes a triangle
with `v_{i+1}`, a pair `v_i v_{i+3}` one with `m_i`, a pair `v_i m_j` one with `v_j` or `v_{j+3}`), and all three
midpoint pairs would form a triangle. A direct search answers it. Put `v₀ = 0` and take the edges of the hexagon among
the unit vectors with denominator 80; each long diagonal `v_{j+3} − v_j` must be a sum `c + c′` of two unit vectors,
and then `m_j = v_j + c` is at distance 1 from `v_j` and `v_{j+3}`. Over `ℚ(√7)`, `hexagon_search.py 7 80 400` finds
62 256 sets of nine points with the twelve unit pairs: 46 512 span `M`, 14 688 span `M` plus one edge and 1 056 span
`M` plus two edges. Over `ℚ(√31)` the counts are 4 288, 1 728, 1 920 and 640; over `ℚ(√15)`, `ℚ(√23)` and `ℚ(√39)`
there are none with denominator 80. So each of the three nine-vertex graphs with `χ_c = 3` is a unit-distance graph
over `ℚ(√7)` and over `ℚ(√31)`, and `M`, with twelve edges, is a witness with the fewest vertices and, among those,
the fewest edges. The stored `witness_q7m.json.gz` is one of the listed realisations of `M`, translated:
`v₀, …, v₅ = (√7/4, 1/4), (√7/4 − 1, 1/4), (−3/4, −√7/4), (0, 0), (−1, 0), (−1/4, √7/4)` and
`m₀, m₁, m₂ = (0, 1), (√7/4 − 1, −3/4), (−1/2 − √7/4, 1/4)`, with the hexagon and the six directed 6-cycles of the
proof as its listed cycles (a first version listed each 6-cycle twice; the duplicates were removed before it was
stored). `check_small.py` verifies it, and the SAT refutation of its formula is certified by `kissat`, `drat-trim` and
`cake_lpr`.

A referee checked the value-3 material at 17347f14 (`finite_witness/indep_V3/`) and confirmed every claim with
programs of its own, among them all `2^28` labelled graphs on 8 vertices and a Burnside count of the triangle-free
graphs on 9 vertices that uses no isomorphism test (`688 383 360 = 1 897 · 9!`; for "no homomorphism to `K_{8/3}`",
`1 088 640 = 3 · 9!`). Its main finding: the `ℚ(√31)` growth could not be reproduced from its description, as the
seed was not stored. The seed is now stored (`q31_seed.json`: 0, the 156 unit vectors with denominator 80, and two
points closing a 5-cycle); the growth stops at 367 vertices and deletion gives exactly the stored nine points. The
remark that the growth over `ℚ(√15)` and `ℚ(√39)` gave witnesses with 22 and 25 vertices was not reproducible either
(the referee's samples gave 13–25 and 17–44 vertices, depending on the seed); it now says only that the size depends
on the seed and that the least size there is open. The referee also realised all three graphs exactly (`M` and `H₇`
over `ℚ(√31)`, `M + m₀m₁ + m₁m₂` over `ℚ(√7)`), as the search above does; asked for Vince's and Bondy–Hell's papers to be
cited for the numerator bound; and asked for the proof by hand to name the three 6-cycles `C₀, C₁, C₂` it uses
(`C_{k+3}` is `C_k` reversed). All of this is applied.

## A 157-vertex witness for `7/2` over `ℚ(√11)` (4 October, night)

The growth from the 76-vertex graph over `ℚ(√11)` with at most 100 new points per round (instead of 200) stopped after
51 rounds at 573 vertices, and deletion left a second vertex-critical witness with 170 vertices (458 edges), different
from `witness_q11`. The two share 135 vertices; their union has 205. Deleting vertices from the union in a random
order (the deletion program with seed 1, 105 minutes) left 157 vertices and 409 edges: `witness_q11b.json.gz`. It is
vertex-critical (`critical.py`, `check_critical.py`), and its lower bound is certified like the others: `kissat`,
`drat-trim` on the stored core proof (`check_witness.py`), and the second encoding (`verify_independent.py`) refuted
again by `kissat`, verified by `drat-trim` and, in LRAT form, by `cake_lpr`. So the smallest known witness for
`χ_c(ℚ(√11)²) = 7/2` has 157 vertices; other random orders are running.

## A full reading of the three-colours paper, and the 191 witness reproduced (4 October, night)

A referee read the whole paper at 84307c57, with priority on what changed today (Section 10, the Questions), checked
the new points, cycles and 1-chain identities, reran `check_small.py`, `small_triangle_free.py`, `nine_vertices.py`,
`hexagon_search.py`, the window checkers and the computation of `κ₁` (largest value `4/19` for `11 ≤ p < 3000`), and
found no mathematical error. One sentence of the introduction was false: Proposition 6 is not used only for Corollary
5, since Lemma 19 uses its case `f ≥ 3` (proved by hand from Weil's bound); only its case `f = 1`, `p ≥ 11` rests on
the computation. The sentence on the referee of the `7/2` witnesses had become stale (it does not cover the
157-vertex witness), Question 3 said "above 4" where Lemma 21 already fails at 4, and the bound `19/4` now comes with
an explicit map, `4a + 5b`, which takes the values 4, …, 15 on the twenty elements of norm 1 of `𝔽₃₆₁`. All applied.

The programs of `finite_witness/` reproduce `witness_q191` exactly, as they do `witness_q455`: 89 growth rounds to
3 258 points, deletion to the stored 293 vertices (45 minutes), and the same criticality certificates.

## Is `χ_c(ℚ(√59)²) = 4` attained? Two probes, both negative (4 October, night)

Question 3 of the paper asks whether some finite unit-distance graph over `ℚ(√59)` has `χ_c = 4`; by compactness this
holds if and only if every proper colouring `c: F² → ℤ/4` has a tight cycle. Two kinds of colourings that would
answer it in the negative were tested, without success (nothing here is a result).

*Characters.* If a character `φ` of `F²` maps every unit vector into `[1/4, 3/4]`, then `c = ⌊4φ⌋` is a proper
4-colouring, and an arc `x → x + u` is tight for every `x` exactly when `φ(u) = 1/4`; a tight cycle of `c` is a
nonnegative relation among the unit vectors `u` with `φ(u) = 1/4`. When `φ` is locally constant at finitely many
places, that set is open in the adelic topology of the circle, hence dense in both real circles, and a nonnegative
relation exists (the convex hull of the torus of the two complex places contains 0 inside); so these colourings have
tight cycles (a sketch, not refereed).

*Monotone colourings.* If some linear height `h` on `F² ⊗ ℝ` makes `c(y) − c(x) ∈ {1, 2}` for every unit pair with
`h(y − x) > 0`, every tight arc goes up and there is no tight cycle. On the 406-point 4-chromatic graph of
`data/quadratic_planes/q59.json` such a colouring exists for no height through one real embedding (68 types) and
for 4 of 1 000 random heights through both; on its union with one rotated copy (790 points, 1 953 edges) for none of
the 122 types and 300 random heights tried (`monotone.py`, `rotunion.py`; the radius-2 ball of the unit vectors with
denominator 210, 5 941 points, is too sparse to say anything: every height works there).

The 2-adic colourings (residues in `𝔽₄`) have tight 4-cycles, and at levels 2 and 4 the 2-adic plane also has
4-colourings that do not factor through `𝔽₄` (`level.py`); whether the periodic ones always have tight cycles in the
plane, and what an aperiodic colouring without tight cycles could look like, is open.

## A 155-vertex witness for `7/2` over `ℚ(√11)` (5 October, night)

Two more random orders on the 205-point union of the two 170-vertex witnesses left 173 and 161 vertices. The 157- and
161-vertex witnesses together span 170 points (462 edges), and deleting vertices from that union in random orders left
155 vertices and 404 edges (one order), 156 (two orders) and 157 (one order). The 155-vertex graph is vertex-critical
(`critical.py`, `check_critical.py`), and its lower bound is certified like the others: `kissat` refutes the formula
of `check_witness.py` (with the colour of `fixed_vertex` 108, of degree 17, fixed) in about 20 s, `drat-trim` keeps
236 546 of 451 597 lemmas (11 565 of 16 041 clauses in the core), and `check_witness.py` verifies the stored core
proof; the second encoding (`verify_independent.py`, 1 880 variables) is refuted again by `kissat`, its proof is
verified by `drat-trim` (226 574 of 434 641 lemmas in the core) and, in LRAT form, by `cake_lpr`. It replaces the
157-vertex graph as `witness_q11b.json.gz` (same file names; paper, note, READMEs and test updated). Two of the
deletion runs were stopped by a restart of the machine and resumed from their saved states: a vertex shown necessary
in a set stays necessary in every subset (a colouring of `S − v` without tight cycles restricts to one of `S′ − v`), so
only the vertices not yet tested were tested. How small a witness can be is open; all the witnesses so far come from
the same two growths, and a new growth (which also lists the reverse of every tight cycle found) is being reduced.

The referee's `referee_check.py`, run on the 155-vertex witness, reported that its cycle list repeated 563 of its
1 836 cycles (the deletion program and the union of the witnesses appended cycles without removing repeats; no other
stored witness has repeats). Harmless for the proof, but untidy: the repeats are removed (1 273 cycles, same points,
edges, colouring and criticality certificates) and both formulas refuted and checked again (`kissat` in 23 s;
`drat-trim` keeps 255 776 of 450 602 lemmas; the second encoding verified by `drat-trim` and `cake_lpr`). We then ran
all the referee's programs, unchanged, on the new files (`indep_W/results/witness_q11b.log`): the points and all
11 935 pairs (404 unit pairs, all listed), the colouring and the cycles; its own encoding and a third one with
two-sided arc indicators, each refuted by `kissat` and checked by `drat-trim` and `cake_lpr`; its own lazy SAT loop,
which rebuilds a cycle list from scratch (660 cycles, refuted and checked the same way); every formula clause by
clause, the stored one included, and `drat-trim` and `cake_lpr` on the stored proof; and the 155 criticality
certificates through explicit `(7N, 2N + 1)`-colourings with `N = 154` (`χ_c(H − v) ≤ 1078/309 < 7/2`). No error.

## Small witnesses for the value 3 over `ℚ(√15)` (5 October, night)

Question 3 of the paper left the least size of a witness for `χ_c = 3` over `ℚ(√15)` open (nine vertices are needed in
every plane without unit triangles; they suffice over `ℚ(√7)` and `ℚ(√31)`). The growth of `finite_witness/` with
`(p, q) = (3, 1)` from 70 seeds (0, the unit vectors with denominator 80 or 160, and the five points of one unit 5-cycle
through 0, a different 5-cycle each time; 63 growths ended with a witness) and 174 deletions (the lowest-degree order,
and three random orders for each of the 37 growths from denominator 80) gave witnesses with 13 to 41 vertices; the 30 smallest all have 13 vertices and 18 edges and are one graph up to
isomorphism (a vertex joined by paths of length 2 to the five branch vertices of a theta graph; every cycle of a
minimum cycle basis has length 5). It is stored as `witness_q15.json.gz`, checked by `check_small.py` (all `3^13` maps:
810 colourings, each with a listed tight cycle; no homomorphism to `K_{11/4}`; vertex-critical) and by a refutation
certified by `kissat`, `drat-trim` and `cake_lpr`, and `grow.py`, `minimise.py` and `critical.py` reproduce it from
`q15_seed.json`. The nine-vertex graphs do not appear: `hexagon_search.py` finds no realisation of the twelve edges of
`M` over `ℚ(√15)` with denominators 48, 68, 80, 104, 112, 120, 136, 160, 208, 221, 240, 272 and 320, although unit
5-cycles exist there (for example `2a + 2b + c = 0` with `a·b = −7/8`, which needs `√15`), and a 3-adic count (modulo `π⁶`,
`π² = 15`) finds sums of five unit vectors equal to 0 there too. So over `ℚ(√15)` the least size is between 9 and 13 (a guide, not
a result: the growth only uses some denominators). Over `ℚ(√39)` the smallest witness found (30 seeds) has 17 vertices.

A side remark that turned out wrong: over `ℚ(√23)` no unit 5-cycle appears with the denominators 80, 160, 240, 320,
480, 1120 and 1360, which suggested that there are none; with 1040 = 16 · 5 · 13 there are (they need unit vectors
whose denominator contains 13), so the absence of the nine-vertex graphs over
`ℚ(√23)` with denominator 80 says nothing either.

## A witness for `7/2` over `ℚ(√911)` (5 October)

The growth from the 327-vertex 4-chromatic graph over `ℚ(√911)` (denominator 1560) stopped after 63 rounds at 873
vertices with 54 listed cycles (`grow.py` reproduces it exactly: points, edges, colouring and cycles), and that graph
is a witness: certified with both encodings (`kissat` refutes each in about 55 s with the colour of a vertex of
largest degree fixed; `drat-trim` verifies both proofs, `cake_lpr` the LRAT form of the second). The working copy of
`minimise.py` was too slow on it (half an hour for its first refutation through python-sat), so the deletion used
`kissat` directly: refute the current set, keep the vertices whose "has a colour" clause is in the clausal core of the
proof (`drat-trim -c`; a vertex outside the core can be dropped together with the cycles through it, which an
uncoloured vertex satisfies), then delete the lowest-degree vertices one at a time and then in blocks of adaptive size
(up to 32; a block is halved when the rest has a colouring with an acyclic tight digraph, after listing the tight
cycles of the colourings found). The cores alone took 873 vertices to 730, single deletions to 707 and the blocks to
489; from there the same deletion in blocks with CaDiCaL (one incremental solver, failed-assumption cores, at most 3
million conflicts per call) was faster (two runs from the same 489 vertices: the `kissat` one, stopped, had 430
vertices left when the CaDiCaL one had 413). Near the end each refutation took several minutes; splitting it into two
cases (the colour of a neighbour `w` of the fixed vertex `r` is 2, 3, 4 or 5; with the cycle list kept closed under
reversal, the reflection `c ↦ −c` exchanges 2, 5 and 3, 4, so the cases 2 and 3 suffice) made it much faster: from 334
vertices this run ended in 43 minutes with 324 vertices and 866 edges, every vertex but `r` and `w` shown needed by a
colouring of the rest (the other run, stopped then, still had 327). The result is vertex-critical (`critical.py`,
`check_critical.py`) and certified like the others; it is `witness_q911.json.gz`. With 7 split in `ℚ(√911)` (911 ≡ 1
mod 7), Proposition C1 gives `χ_c ≤ 7/2`, so the witness gives `χ_c(ℚ(√911)²) = 7/2` independently of Theorem F.

The referee's programs (`indep_W/`), run by us, unchanged, on `witness_q911` (`indep_W/results/witness_q911.log`)
found no error: the points and all 52 326 pairs (866 unit pairs, all listed; 58 unit vectors occur as edge
differences), the colouring and the 494 cycles (4 of them tight under the stored colouring); its own encoding (3 710
variables, 35 903 clauses) and a third one with two-sided arc indicators (45 997 clauses), each refuted by `kissat` and
checked by `drat-trim` (549 897 of 1 500 471 and 426 833 of 1 248 741 lemmas in the core) and `cake_lpr`; its own lazy
SAT loop, which rebuilds a cycle list from scratch (unsatisfiable after 134 iterations, with 380 cycles of lengths 7
to 28, in 795 s), refuted and checked the same way (2 058 959 of 5 833 449 lemmas); every formula clause by clause, the
stored one included, and `drat-trim` and `cake_lpr` on the stored proof; and the 324 criticality certificates through
explicit `(7N, 2N + 1)`-colourings with `N = 323` (`χ_c(H − v) ≤ 2261/647 < 7/2`). It took four runs, all in the log:
a restart of the machine cut the first and the third, and in the second the disk filled up while `kissat` wrote the
proof of the rebuilt formula, so that proof was cut short and could not be checked; the third and fourth runs repeated
the steps from that proof on with the proofs kept in memory (`/dev/shm`).

## The Theorem W scan up to 10 000 (6 October)

- **Below 2000.** Every squarefree `d ≡ 11 (mod 12)` below 2000 (155 values) has an exact Theorem W certificate, now in
  `data/quadratic_planes/winding/scan` (the smallest file any run found for each `d`; 50 MB in all). Most of them come
  from share Y (every `D ≤ 6000` with `6 | D` and at least 24 unit vectors, fewest vectors first), the others from the
  earlier shares and from this machine. Six are unions of denominators: 1523, 1643 and 1763, for which the
  floating-point search found no infeasible single denominator, and 1787, 1883 and 1907, where a union gave the smallest
  file. Both checkers accept all 155 on this machine (`scan/checks.txt`). Since Theorem 1 covers every
  `d ≡ 11 (mod 12)`, the scan is now a check of it field by field that uses Theorem W but not the proof of Theorem 1.
- **Between 2000 and 10 000.** Shares Z1 and Z2 ran the same search (every single denominator `D ≤ 6000` with `6 | D`
  and at least 24 unit vectors, fewest vectors first; then unions of two or three of the richest) over all 611
  squarefree `d ≡ 11 (mod 12)` with `2000 < d < 10 000`. They certified 593: 509 with a single denominator and 84 with a
  union (`D` the least common multiple). For the other 18
  (`4787, 5507, 5843, 6827, 7235, 7283, 7451, 7883, 8123, 8363, 8387, 8627, 8747, 8843, 8903, 9203, 9323, 9587`) the
  floating-point search found no infeasible set; that says nothing about these fields, which Theorem 1 covers. 591 of
  the certificates (327 MB) stay on the shares' branches `claude/winding-share-z1` and `claude/winding-share-z2`;
  `scan/beyond2000.tsv` lists all 611 values with `D`, the sizes, the branch, the git blob id and sha256 of each stored
  file, and the verdicts. Both checkers accept all 591 here: `check_w.py` in 24 369 s in all (the longest, `d = 8867`
  with `D = 882 180` and 317 824 nodes, in 1 569 s), `check_w_indep.py` in 2 723 s (the longest, `d = 2207` with
  `D = 3432`, in 239 s). The other two were checked once, by `check_w.py` on the machine that wrote them, and not kept,
  being over the 50 MB per file that those machines allowed themselves: `d = 5207` (`D = 3996`, 34 vectors, 4 165 215
  nodes, 113 MB) and `d = 7763` (`D = 1 062 270`, a union, 66 vectors, 1 029 909 nodes, 92 MB; writing it took about
  15.5 hours, after two attempts cut by restarts of that machine).
- **The two cases of Theorem 1 show in the search.** Of the 306 values `d ≡ 23 (mod 24)` between 2000 and 10 000, 304
  have a certificate with a single denominator (one, 8903, has none; one needed a union). Of the 305 values
  `d ≡ 11 (mod 24)`, only 205 do: 83 needed a union and 17 have none. Below 2000 the three values that needed a union,
  1523, 1643 and 1763, are `≡ 11 (mod 24)` as well. This matches the proof: for `d ≡ 11 (mod 24)` the vectors `u₁, ū₁`
  and their rational rotations have a character into `[1/3, 2/3]` for every `N`, and Theorem 1b needs a third vector (an
  observation about this search, nothing more).
- **Sizes.** The certificates grow with `d` but unevenly: half of those between 2000 and 10 000 have at most 3 381
  nodes; a few need millions. A certificate with fewer vectors is not a smaller file: for `d = 1643` a union with 186
  vectors (`D = 33 538 186 500`) gives 84 766 nodes and 3.9 MB, against 565 086 nodes and 15.8 MB for the union of two
  denominators with 66 vectors (`D = 460 362`). For `d = 443` the only certificate found (`D = 3042`, 50 vectors,
  1 120 623 nodes) takes 31 MB, most of the directory; a union of two denominators with 194 vectors (`D = 51 714`) was
  given 6 hours to be certified here, in case its file was smaller, and did not finish (for 55 minutes of that time it
  was paused to free a core for other work); the 31 MB file stays.
- **Search tools.** `single_scan.py`, `union_search.py` and `union_cert.py` (the shares' scripts; `union_cert.py` now
  takes an output directory and calls `check_w.py`, identical to the shares' `check_w_hard.py`) are in
  `data/quadratic_planes/winding/`.
- **`ℚ(√11)`, a smaller witness for `7/2`: none.** Deleting vertices in 21 random orders from the 288-point graph
  `u11_r4` (each run with the case split) gave vertex-critical witnesses with 179 to 206 vertices; none is below 155.
- **Tests.** The slow tests of this branch all pass: 47 at the first run; the 6 that need `drat-trim` were skipped there
  (not on the path) and pass with `DRAT_TRIM` set.

## Finite witnesses at four colours (6 October)

Question 3 of the paper asked whether `χ_c = 4`, when it is the value for a plane (for example over `ℚ(√59)`), is
attained by a finite unit-distance graph; the probes of 4 October were negative. The answer is yes, in general, but
without a bound on the size.

- **A tight square or a character (Lemma F13).** In the proof of Theorem W⁺ the only use of `p < 4q` is that the
  two sides of a square, `ℓ(x, s) + ℓ(x + s, t)` and `ℓ(x, t) + ℓ(x + t, s)`, are equal. For a 4-colouring they lie
  in `[2, 6]` and are congruent modulo 4, so they can differ only as `2` and `6`, and that says exactly that
  `x → x + s → x + s + t → x + t → x` is a *tight square*, a tight cycle. So a 4-colouring without tight squares
  still gives a character with all generators in `[1/4, 3/4]`, and conversely (`⌊4ξ⌋` has none). With the
  perturbation argument of Lemma F11: if `S` is finite, `κ(S) ≤ 1/4` and the Cayley graph is 4-colourable, every
  4-colouring has a tight cycle, and by compactness a finite subgraph has `χ_c = 4` (Corollary F14). Conversely a
  finite witness `H` needs `κ(U_H) ≤ 1/4` for its edge vectors.
- **A finite set at 1/4 (Proposition F15).** As in the proof of Corollary F12 for `7/2`: when (a), (b) and (7) fail,
  the proof of Theorem F, run one finite set at a time, gives a finite `U` with `κ(U) ≤ 1/4`. So whenever
  `χ_c(F²) = 4`, some finite unit-distance graph in `F²` has `χ_c = 4` (Theorem F16), for example over `ℚ(√59)`,
  `ℚ(√83)` and `ℚ(√3, √11)`; with Corollary F12, `χ_c(F²)` is attained whenever it is at most 4.
- **Referee.** An independent checker found no error and two programs of its own (C and Python, no shared code)
  found no counterexample on every abelian group of order at most 16 (and `ℤ/18`, `ℤ/3 × ℤ/6`): 474 classes of
  connection sets with a 4-colourable Cayley graph, 163 613 685 colourings. Its corrections are applied: the lemma's
  hypothesis is "no tight square" (a tight 4-cycle need not be a square: `ℤ/8`, `S = {±1, ±2}`, `c(2k) = k`,
  `c(2k + 1) = k + 2`), the integral form of the relations, rational `q/p` in the converse, the choice of `k` in
  F15, and the induced subgraph in F16. Its programs are in `data/number_fields/circular/at_four/indep/`.
  As far as we know the averaging under "no tight squares" and the attainment at 4 are new; the fact that a
  4-cycle winds at `p/q = 4` only when it is tight is elementary, and we did not search the literature for it.
- **The growths over `ℚ(√59)`.** The colouring-guided growths with `PQ = 4/1` and the unit vectors of denominator
  `D = 210`, `2730` and `1050` stopped at their limits, at 12 099, 8 016 and 12 061 points, all without a witness
  (nothing here is a result). For `D = 210` no witness
  exists: the character `θ = (89/118, 1/2, 89/118, 1/2)` keeps all 108 unit vectors with denominator 210 at margin
  at least `15/59 > 1/4` (exact, by enumeration; the referee found another one, `−15a/59 − b/2 + 29c/118`, with the
  same margin), so every graph built from them has `χ_c ≤ 59/15`. For `D = 1050` the character
  `θ = (3/8, 5/8, 5/8, 5/8)` has margin exactly `1/4`, and a floating-point MILP finds none with margin `0.2501`
  (infeasible at `51/200`, `251/1000` and `2501/10000`); an exact certificate that no character maps these 150
  vectors into the open interval `(1/4, 3/4)` is being computed. For `D = 2730`: feasible at `1/4`, infeasible at
  `13/50`, and undecided at `51/200` within 30 minutes.
- **Files.** `notes/circular_planes.md` §6.9 and §7, `papers/three-colours/` (subsection "Finite witnesses at four",
  abstract, introduction, Question 3), `papers/winding/` (Proposition `prop:four` in the section on finite witnesses),
  `data/number_fields/circular/at_four/`, `tests/test_at_four.py`.

## Explicit unit vectors with `κ = 1/4` over `ℚ(√3, √11)` (6 October, evening)

- **Exact.** The 27 unit vectors `R₆₀ʲ R_Aᵏ R_Gˡ (1, 0)` (`j, k, l ∈ {−1, 0, 1}`; `R_A`: cosine 5/6, sine √11/6, the
  angle of the Moser spindle; `R_G`: cosine 11/14, sine 5√3/14) have `κ = 1/4`: the character
  `θ311 = (5/24, 5/12, 0, 1/2, 7/12, 1/2, 7/24, 0)` on the coordinates over `(1, √3, √11, √33)/84` has least
  distance exactly `1/4` (values `1/4, 1/3, 1/2, 2/3, 3/4`), and the open-interval certificate (23 relations,
  12 073 nodes, 8 519 leaves, one minute) is accepted by both checkers, now extended to this biquadratic plane
  (`check_open.py` also accepts `P/Q = 4`). By Corollary F14 a finite `χ_c = 4` witness lies in the Cayley graph of
  these 54 vectors; with Theorem W⁺, `χ_c(ℚ(√3, √11)²) ≥ 4` without Theorem F. Floating point (MILP): without `R_G`
  the margin is `3/11` (for 15, 21 and 27 vectors with `|k| ≤ 2, 3, 4`), with `R₆₀` and `R_G` alone `1/3`, and
  replacing `R_G` by the rational rotation `(3/5, 4/5)` or by `(4/7, √33/7)` gives `34/121` and `62/221`. Of the
  27 vectors, three can be dropped (float). The tight vectors of `θ311` have a positive relation of length 8,
  `R_A⁻¹` times the Eisenstein relation `3ζ̄ + g + ζ − 3ζ̄g = 0` (`ζ = e^{iπ/3}`, `g = (8 + 5ω)/7` the rotation
  `R_G` as a complex number).
- **The witness.** A colouring-guided growth (`PQ = 4/1`, lazy SAT on tight cycles, from the ball of radius 2 in
  the Cayley graph) is running; nothing found yet.
- **Other attempts at an explicit witness for 4 (no result).** (1) Periods at one base point: for a 4-colouring of
  a finite `H` without tight cycles, the period `Λ(W)/4 − #(steps in −U)` of a closed walk at `0` is an integer,
  additive, unchanged by backtracks and by exchanging two steps whose square lies in `H`, and strictly inside
  `(mn(ρ), mx(ρ))` for the walk of a relation `ρ` that uses each vector with one sign; so an infeasible integer
  system on periods, with the homotopies inside `H`, proves `χ_c(H) = 4` without averaging. Over `ℚ(√59)` (the 50
  vectors) the system stayed feasible with 2 926 relations of `l1` norm up to 33: the box `[1/4, 3/4]` of the
  certificate is the limit of these constraints over all relations and needs long ones. (2) Distance graphs on
  `ℤ` with `κ = 1/4` have witnesses on intervals of 8–12 points (with triangles) and 16–29 points (triangle-free),
  of the order of the largest distance; our lattices have rank 4. (3) The points `(a, e√59)/D` of `ℚ(√59)²`
  (norm-one elements of `ℚ(√−59)`) have `κ ≈ 29/59`: nearly bipartite.

## An explicit graph with `χ_c = 4` over `ℚ(√3, √11)` (6 October, night)

- **Result (certified).** `finite_witness/witness_q3_11.json.gz`: 1 874 points of `ℚ(√3, √11)²` (denominator 84),
  all 8 085 unit pairs as edges, a proper 4-colouring, and 4 992 listed cycles (4 916 of length 4, 52 of length 8, 24
  of length 12) such that every proper 4-colouring has a tight one: the formula of `check_witness4.py` (sha256
  `febd6b3d…`) is refuted by kissat 4.0.4 in 16 seconds and drat-trim checks the proof. A referee wrote its own
  programs from the file format (`indep_W4/`): all 1 755 001 pairs recomputed exactly and in floating point; its own
  encoding (16 344 variables, 85 843 clauses, one variable per tight arc); kissat `s UNSATISFIABLE`, `drat-trim -L`
  `s VERIFIED`, `cake_lpr` `s VERIFIED UNSAT`; its tests reject a moved point, an improper colouring and a cycle
  through a non-edge, and find the formula satisfiable without the cycle clauses. So `χ_c(H₄) = χ(H₄) = 4`: the value
  4 of Theorem F16 is attained by an explicit graph.
- **How (base-point periods, Lemma F17 of the note).** For the 27 vectors of `at_four/q3_11.py`, the integer system
  "an integer homomorphism `p` on the relation lattice with `p(ρ)` strictly inside `((P − 3N)/4, (3P − N)/4)`" is
  still feasible with all 18 138 relations of squared norm at most 14, but a counterexample search (`per_cegar.py`:
  each solution refuted by a shortest relation outside its range, CP-SAT) added to the 4 641 relations of squared norm
  at most 12 41 relations of length 8, after which no `p` is left (33 seconds): each is `R_A^k` times a relation among
  the vectors `ζ^j g^l` with a coefficient 2 or 3 (absolute coefficients 3, 3, 1, 1 for 17, such as
  `3ζ̄ + ζ + g − 3ζ̄g = 0`; 3, 2, 1, 1, 1 for 14; 3, 2, 2, 1 for 10), of squared norm 20, 16 or 18; an infeasible core
  has 256 relations (37 after deletion). The walks of the 256, tied to the basis relations by bubble-sort chains: 13
  230 points (926 chain steps, 27 351 swaps), period system infeasible; the 37 290 cycles that Lemma F17 uses (squares
  and relation walks, both orientations) give a formula that kissat refutes in about a minute; twelve rounds of
  drat-trim clausal cores reduced it to 1 874 points. From the 37-relation core the walks give 4 134 points, but
  kissat did not refute that formula in ten minutes (stopped; its proof file had reached 0.8 GB). The construction is
  reproduced exactly from the stored programs (`construction_q3_11/`).
- **Before (same evening).** A blind colouring-guided growth in the Cayley graph of the 27 vectors (`grow8b`, adding
  blocked or one-colour candidates) reached 19 859 points in 47 rounds without a witness and was paused; on all 4 641
  relations of squared norm at most 12 the period system was feasible. Over `ℚ(√59)` the same search stayed feasible
  (2 926 relations of length up to 33).
- A deletion minimisation of `H₄` is running; nothing is claimed about it yet.

## The construction by base-point periods is complete (6 October, night)

- **Result (proved, refereed).** If `κ(U) ≤ 1/4` (over all characters of `ℤU`), the period system of Lemma F17
  becomes infeasible on a finite set of relations, so the construction that found `H₄` always succeeds in principle:
  the ranges of a ℤ-basis `r_1, …, r_k` of the relation lattice leave a finite set `Π` of candidate values; for each
  `p ∈ Π` the affine space `{f : Rf = p}` misses the open box `(1/4, 3/4)^U` (otherwise `f` would give a character
  with values in `(1/4, 3/4)`), a separating form is `⟨yR, ·⟩`, and the cone `C_p` of such `y` is rational, so an
  integer `y` gives a nonzero relation `ρ_p = yR` with `p(ρ_p) ≥ (3P − N)/4`. With `S = {r_j} ∪ {ρ_p : p ∈ Π}`, the
  subgraph of `Cay(ℤU, U ∪ −U)` induced by `0`, the walks of the chains and the corners of the swaps has a tight
  cycle in every proper 4-colouring. So Corollary F14 is effective, without compactness, and some finite subgraph of
  `Cay(ℤU, U ∪ −U)` has `χ_c ≥ 4` if and only if `κ(U) ≤ 1/4`.
- **Referee.** Correct under the stated hypotheses; fixes applied (`P`, `N` as sums of absolute values; the character
  well defined; the sign of `y` fixed before the cone; `G` defined as an induced subgraph). It noted that `κ` must
  run over all characters of `ℤU`, not only the continuous characters of the plane. Its program `remark_check.py`
  ran the construction on 15 distance sets `D ⊂ ℤ` with `κ(D) ≤ 1/4`: `ρ_p` exists for every `p` (max-norm of `y` up
  to 9, for `D = {2, 6, 9, 11}`), the system on `S` is infeasible, and a SAT encoding without the lemma shows a tight
  cycle in every proper 4-colouring of `G` (9 to 128 vertices); the basis chains alone fail in 10 of the 15 cases.
  The stored copy was rerun (`results/remark_check_all.log`, all 15 pass).
- **Other searches, nothing claimed yet.** Over `ℚ(√2, √3)` a second witness is being built in the same way from 60
  unit vectors (`μ₂₄` times `s^l`, `|l| ≤ 2`, `s = (1 + 2√−2)/3`, one of each pair `±u`): kissat refutes the formula
  on 2 220 points, and clausal cores are shrinking it; it needs two checkers and a referee before any claim. Over
  `ℚ(√59)` the exact certificate for 50 vectors of denominator 1050 is still running.

## A second explicit graph with `χ_c = 4`, over `ℚ(√2, √3)` (6 October, night)

- **Result (certified, refereed).** `finite_witness/witness_q2_3.json.gz`: an induced unit-distance graph in
  `ℚ(√2, √3)²` with 1 657 vertices (denominator 36) and 6 238 edges, a proper 4-colouring, and 6 062 listed cycles
  (5 494 of length 4, 568 of length 8) such that every proper 4-colouring has a tight one. The formula of
  `check_witness4.py` (sha256 `cd6382b7…`) is refuted by kissat 4.0.4 in 38 seconds, and drat-trim verifies the proof.
  A referee wrote its own programs from the file format (`indep_W4b/`): all 1 371 996 pairs exactly and in floating
  point (smallest margin of a non-edge `9.1·10⁻⁶`); its own encoding (15 452 variables, 77 910 clauses) and a second
  one without auxiliary variables, both `s VERIFIED UNSAT` with `cake_lpr`; 77 sanity checks pass. So
  `χ_c(H) = χ(H) = 4`, and with `χ(ℚ(√2, √3)²) = 4`, `χ_c(ℚ(√2, √3)²) = 4` with an explicit graph.
- **How.** The plane is `ℚ(ζ₂₄)`, `ζ₂₄ = e^{iπ/12}`; `U` = the 60 unit vectors `ζ₂₄^j s^l` (`|l| ≤ 2`, one of each
  `±u`), `s = (1 + 2√−2)/3`, with a relation lattice of rank 52 (`κ(U) ≈ 1/6` by a floating-point MILP). The 1 552
  relations with `Σ n_u² ≤ 8` already leave the period system infeasible (no counterexample search); a minimal core has
  279 relations of length 8; their walks and bubble-sort chains span 2 220 points (7 854 cycles), and twelve rounds of
  drat-trim clausal cores give 1 657. The whole construction (`construction_q2_3/`) was rerun twice from scratch, from
  the scratch copies and from the repository copies: every intermediate file and the witness are byte for byte the same.
  The formula built in `ℚ(ζ₂₄)` arithmetic equals the one built from the plane coordinates.
- **Contrast with `ℚ(√59)`.** There every unit set tried has `κ ≥ 1/4`: for the 150 vectors with denominator 1050
  the character of `at_four/theta59_1050.json` has margin exactly `1/4`, and whether `κ = 1/4` is still being
  certified. If it is, that is the boundary case of the remark after Lemma F17, where the refuting relations can be
  long (the search found none up to length 33); over `ℚ(√2, √3)`, with `κ ≈ 1/6`, short relations do.

## Audit of the base-point periods passages (6–7 October, night)

- **Audit (no mathematical error).** An independent reader checked Lemma 24 of the paper (Lemma F17 of the note), the
  paragraph after it, the remark after it, Corollary 8 with its converse, and the two explicit witnesses at 4,
  recomputing every count from the data files with an exact-integer script of its own (all pairs, edges, colourings,
  cycles, denominators, the fixed vertex, the 27 and the 60 vectors) and rerunning the integer-programming steps of the
  constructions; it did not rerun the SAT proofs. Every step of the proofs is correct, including the "if and only if" of
  the remark.
- **A factual error, corrected.** The paper said that the construction found a finite subgraph with `χ_c = 4` of the
  Cayley graph of the 27 vectors over `ℚ(√3, √11)`. It did not: the points of `H₄` lie in `ℤU`, but 198 of its 8 085
  edges are unit vectors outside `±U` (12 directions up to sign), because the clausal cores were taken with all unit
  pairs as edges (`certify4.py`, `make_final4.py`); only 18 of the 27 directions occur among the other 7 887 edges.
  Likewise 39 edges of `H₄′` (17 directions) lie outside the 120 vectors over `ℚ(√2, √3)`. Checked here again with exact
  arithmetic. The sentence now says what was found.
- **Other corrections.** Only the compactness step of Corollary 8 is made effective; the set of Proposition 10 still
  comes from compactness (introduction, after Theorem G, Question 3, note). The remark needs `S = U ∪ −U` with
  `U ∩ −U = ∅` (no element of order 2, automatic in `F²`); its construction is effective rather than explicit (`Π` can
  be very large); and if `G` is not 4-colourable, `χ_c(G) > χ(G) − 1 ≥ 4`. The abstract says tight squares, and that the
  computer-assisted step is also used for the attainment of 4. The length and the range of a relation are defined before
  use. The `ℚ(√59)` sentence says what was run: 50 of the 150 vectors with denominator 1050, a search that stopped with
  a feasible system of 2 926 relations of length at most 33. Only `χ(ℚ(√2, √3)²) ≤ 4` is used (a residue colouring at
  the prime above 2), and `H₄′` reproves `χ ≥ 4`; Theorem E does not give `χ_c = 4` (note). Notation: `ξ` for the
  character, `K_{a/b}`, `r_1, …, r_m`, `𝒮` for the set of relations, `|W|` for the length of a walk, `w = (1 + 2√−2)/3`,
  `A` for the matrix, `X` for the point set. Smaller: "each with a coefficient ±3", `j ∈ ℤ/24`, "written from scratch by
  a referee without repository code", "its use for `ℚ(√3, √11)`".
- **The Cayley subgraphs (certified; to be integrated).** On the same points, with only the edges in the construction's
  directions (7 887 and 6 199 edges), the formula with the listed cycles is satisfiable; adding the tight cycles of each
  satisfying colouring (751 and 422 in three and two rounds) makes it unsatisfiable, three rounds of clausal cores leave
  3 389 and 5 264 cycles, kissat refutes both formulas (14 and 26 seconds), and drat-trim and `cake_lpr` verify both
  proofs. So the subgraph of the Cayley graph of the 54 vectors induced on the points of `H₄` has `χ_c = 4`, and
  likewise for the 120 vectors over `ℚ(√2, √3)`: the original sentence holds for these subgraphs. They will be stored as
  witness files after an independent check.
- **`ℚ(√59)`, nothing claimed.** A floating-point MILP finds a character with margin at least `1/4` also on
  `U_1050 ∪ U_390` (not the `θ` of `theta59_1050.json`, whose margin on `U_390` is `1/52`), so this union gives nothing:
  every unit set tried over `ℚ(√59)` has `κ ≥ 1/4`, the boundary case of the remark. The counterexample search for
  periods on all 150 vectors with denominator 1050 (a basis of 146 relations, of lengths 6 to 18) stayed feasible for 12
  rounds (2 hours). The exact certificate for `κ(U_1050) = 1/4` (about 2 million nodes, 30 MB compressed) is assembled;
  its two checkers were running when the machine restarted (9 October, 08:30 UTC). Started again, the independent one
  (`check_open_indep.py`) accepted it in 336 seconds (format, the 150 units, the 146 relations and the tree of 1 997 203
  nodes; that the units are all of `U_1050` is a separate check); the other is still running.

## Explicit subgraphs of the Cayley graphs with `χ_c = 4` (9 October)

- **Result (certified).** `finite_witness/witness_q3_11_cayley.json.gz`: the 1 874 points of `H₄` with only the 7 887
  pairs that differ by one of the 54 vectors `±R₆₀ʲR_AᵏR_Gˡ(1, 0)` as edges, and 3 389 listed cycles (lengths 4 and 8);
  `finite_witness/witness_q2_3_cayley.json.gz`: the 1 657 points of `H₄′` with the 6 199 pairs that differ by one of the
  120 vectors `±ζ₂₄^j w^l`, and 5 264 cycles. Every proper 4-colouring has a tight listed cycle: kissat refutes both
  formulas, drat-trim verifies the proofs, and `cake_lpr` accepts their LRAT forms. `check_witness4.py` now also checks
  a `generators` key: unit vectors, distinct up to sign, the edges exactly the pairs that differ by one of them or its
  negative, and every point joined to the origin. So the subgraph of the Cayley graph of the 54 vectors induced on the
  points of `H₄` has `χ_c = 4`: the finite subgraph of Corollary 8 for these vectors, explicit, and the sentence of the
  paper that the audit corrected holds for it.
- **How** (`construction_cayley/`). With the listed cycles only, the restricted formulas are satisfiable; three rounds
  (two for `H₄′`) of adding every tight cycle that a depth-first search finds in the tight arcs of the satisfying
  colouring (349 + 133 + 269, and 165 + 257) make them unsatisfiable, and three rounds of clausal cores leave 3 389 and
  5 264 cycles, all of length 4 or 8. Rerun from the repository copies, the construction gives both witness files, both
  formulas and both DRAT proofs byte for byte.
- **Not a route over `ℚ(√59)`.** The leaves of the certificate for `κ(U_1050) = 1/4` give the relations of the remark
  directly (a leaf's `y` combines the relations fixed on its path into one outside its range), but they are long: among
  the first 300 000 leaves there are 139 517 distinct ones, of median length 88, and only 2 785 of length at most 12.
- **Referee.** An independent referee (`finite_witness/indep_W4c/`, programs written from the file format) rebuilt the
  27 and the 60 vectors in its own arithmetic, checked the Cayley pairs, the colourings and the cycles exactly, and
  refuted its own encoding of both formulas with kissat, drat-trim and `cake_lpr` (it also checked the stored proofs,
  through LRAT with `cake_lpr`); 29 mutations of each file are rejected; no discrepancy. It notes that only 18 of the 27
  directions and 36 of the 60 occur among the edges, and that the stored colourings are proper on the full unit-distance
  graphs on the same points. Its programs, rerun from the repository copy, give the same formulas and verdicts.

## A character with values in `ℤ/4` at the place above 2 (9 October)

- **Result (refereed; the colouring itself is Fischer's for quadratic fields).** Proposition F15′ (paper, Proposition
  11): if a number field `F` has a place `v | 2` with `F_v ≅ ℚ₂(√3)`, then `c(x, y) = λ(x + iy)`, where `λ(z₀ + z₁ζ +
  z₂ζ² + z₃ζ³) = z₀ + z₁ + 2z₂ + 3z₃ mod 4` on `O_w = ℤ₂[ζ]`, `ζ = (√3 + i)/2`, is a homomorphism of `ℤT` to `ℤ/4`
  with `c(T) ⊆ {1, 2, 3}`. So `κ(U) ≥ 1/4` for every finite `U ⊂ T`, and `F²` has a homomorphism to `K₄` without tight
  squares. The proof is a finite computation in `O_w/4O_w` (256 residues, 192 units, 24 of norm one: `ζᵏ` and `(1 +
  2i)ζᵏ`), checked by `at_four/quarter_character.py`; exactly twelve additive maps `O_w/4O_w → ℤ/4` vanish on none of
  the 24, the maps `z ↦ λ(ζᵏz)`.
- **What is not new.** For `ℚ(√d)`, `d ≡ 3 (mod 8)`, such a colouring is Fischer's (1990, Theorem 10(i)): a linear
  form into `ℤ_(2)` reduced modulo 4. For `ℚ(√59)` it is `x₁ − 5x₂ + 3y₁ + 15y₂ mod 4` (`√59 ↦ s√3`, `s ≡ 5 mod 8`).
  For `ℚ(√p, √q)` Fischer (1994) proved that additive 4-colourings into `ℤ/4` exist under congruences modulo 16 and
  32; the proposition needs only the place. When `v` is the only place above 2, as for `ℚ(√d)`, the twelve maps are
  all the homomorphisms `ℤT → ℤ/4` with values in `{1, 2, 3}` on `T` (the residues of `T` modulo 4 are all 24, by weak
  approximation), so Fischer's map is one of them. What is new is the circular reading, `κ(U) ≥ 1/4` for every `U`,
  and the statement for every field with such a place.
- **Consequences.** Over `ℚ(√59)`, `ℚ(√83)` and `ℚ(√3, √11)` every finite `U` with `κ(U) ≤ 1/4` has `κ(U) = 1/4` (the
  27 vectors over `ℚ(√3, √11)`, and `U_1050` over `ℚ(√59)` once its certificate is checked), and the tight-square
  alternative of Corollary 8 never applies. A finite subgraph with `χ_c = 4` of a Cayley graph of unit vectors must
  contain, for each of the twelve maps, a cycle whose steps all have value 1; its length is a multiple of 4 and at
  least 8. For `U_1050` the 300 vectors take the values 1, 2, 3 on 96, 108, 96 of them for eight of the maps (on 108,
  84, 108 for the other four), and a MILP (HiGHS) finds nonnegative relations of length 8, the least possible, among
  the vectors of value 1 for all twelve maps (for two of them only with 25 minutes instead of 30 seconds) and for `θ =
  (3/8, 5/8, 5/8, 5/8)`.
- **The period method over `ℚ(√59)`.** The period systems of Lemma 24 can only become infeasible through relations
  that are tight for every character at `1/4`; over `ℚ(√59)` characters at exactly `1/4` exist for every `U` (the
  twelve above, and others such as `θ`), so the systems sit on the boundary.
- **`ℚ(√2, √3)` (corrected the same day).** There no homomorphism `ℤT → ℤ/4` maps `T` into `{1, 2, 3}`
  (`quarter_character.py --q2_3`: 384 residues of norm one modulo 4, all residues of unit vectors, and no additive map
  to `ℤ/4` nonzero on them). We first wrote, from a floating-point MILP, that the 60 vectors of `H₄′` have `κ ≈ 0.178
  < 1/4`; that number was the incumbent of a run stopped by its time limit, not the optimum. The exact certificate
  generator refuted it at once (a character maps the 60 vectors into `(1/5, 4/5)`), and the MILP run to optimality
  gives `κ = 1/4`, attained by a character with values `1/4, 1/2, 3/4` (27, 20 and 13 of the vectors) that satisfies
  all 52 relations of the PARI basis exactly. With the certified witness `H₄′°` this gives `κ(U₆₀) = 1/4`. Whether
  some finite `U` over `ℚ(√2, √3)` has `κ(U) < 1/4` is open; nothing in the paper uses the wrong number.
- **Also checked.** The twelve maps on all unit vectors with denominators 30 to 2730 over `ℚ(√59)` (14 denominators, 3
  288 vectors) and several over `ℚ(√83)`; over `ℚ(√3, √11)` on the 27 vectors and all edges of `H₄` and `H₄°`. A SAT
  check: the Cayley witnesses `H₄°` and `H₄′°` both have proper 4-colourings without tight squares (as they must for
  `H₄°`; for `H₄′°` the compactness behind Corollary 8 needs a larger graph).
- **Referee.** An independent referee, with exact programs of its own (the residues of `ℚ₂(ζ₁₂)` and `ℚ₂(ζ₂₄)` modulo
  4, the norm map and Hilbert 90; all unit vectors of `ℚ(√59)`, `ℚ(√83)`, `ℚ(√11)` and `ℚ(√3)` up to denominator 400
  and more; the 27 vectors and both witnesses over `ℚ(√3, √11)` at both places above 2, where every one of the 24
  colourings has a tight cycle (closed tight walks up to length 16 have lengths 8, 12 and 16 only), found no
  mathematical error. Its findings on wording are applied: `d` squarefree, Theorem 10(i) and real fields for Fischer,
  the points where the `d = 59` formula is 2-integral, the sentence on `ℚ(√2, √3)`, the explicit form of the other
  half of Guichard's characterisation, and the names `ζ₁₂` and `η`. It could not reach Fischer's paper (the
  publisher's site refused the download) and judged the attribution against the repository's notes.

## `κ(U_1050) = 1/4` over `ℚ(√59)`, certified (9 October)

- **The statement.** Over `ℚ(√59)`, the 300 unit vectors with denominator 1050, `U_1050`, have `κ = 1/4` exactly: the
  character `θ = (3/8, 5/8, 5/8, 5/8)` of `at_four/` keeps them at distance at least `1/4` from `ℤ` (equality for
  some), and no character maps them into the open interval `(1/4, 3/4)`. By Corollary F14 (paper, Corollary 8), some
  finite subgraph of `Cay(ℤU_1050, U_1050)` has `χ_c = 4`; none is known explicitly, and the growth with these vectors
  (11 882 points) has not found one. Proposition F15′ of this morning gives `κ(U) ≥ 1/4` for every finite `U` over
  `ℚ(√59)`, so `1/4` is reached here.
- **The certificate.** `at_four/cert59_1050_open_4.json.gz` (30 MB): 150 units (one of each pair `±u`), 146 nonzero
  relations, a tree of 1 997 203 nodes and 1 428 192 leaves, depth 48. The repository checker `check_open.py` printed
  VERIFIED after 13 502 s (exact fractions); the separate checker `check_open_indep.py` ACCEPTED it in 336 s;
  `check_theta.py 59 1050 theta59_1050.json cert59_1050_open_4.json.gz` checks that its units are all of `U_1050` and
  that the least margin of `θ` is `1/4`.
- **Where.** `notes/circular_planes.md` (after the `D = 210` sentence), the paper's paragraph on explicit sets at
  `1/4` (PDF rebuilt), `at_four/README.md`, and two slow tests in `tests/test_at_four.py` (the units, and the separate
  checker; the 4-hour run of `check_open.py` is not repeated there).

## OpenAI's proof that `χ(ℝ²) ≥ 6`, rebuilt in Lean (9 October)

- **What.** The repository [openai/math](https://github.com/openai/math) collects 719 manuscripts in 372 families
  produced by an internal OpenAI model (its README; about 42% of the top-line results are formalized in Lean, and
  three manuscripts were withdrawn on 7 October for a sign error). Family 158, *The Euclidean plane is not
  five-colorable* (23 September 2026), proves `χ(ℝ²) ≥ 6`, with no regularity assumption on the colour classes; so
  `χ(ℝ²)` is 6 or 7. The proof is not constructive. An arbitrary proper colouring is averaged over the translations
  and rotations of the plane of real algebraic points; a rigidity theorem (every rotation-invariant probability on the
  dual of that discrete group with no mass on the continuous characters is Haar measure, proved with
  Furstenberg–Zimmer compact extensions) turns the average into a measurable colouring with null exceptions; and an
  argument on colour interfaces, ending with the Moser spindle, excludes such colourings with five colours. It gives
  no finite graph.
- **Our check.** Its formal statement, `OAI.EuclideanFiveColor.no_proper_five_coloring` (`¬ ∃ coloring : ℂ → Fin 5,
  ProperColoring 5 coloring`), is proved in `lean/OAI/Geometry/PlaneColoring/Five.lean` of that repository, with Lean
  4.34.1 and Mathlib d13f23b7, the versions of `lean/` here. We copied the 70 modules of its import closure at commit
  `fd4aeeb2` (30 336 lines, in `Analysis/PlaneSpectrum`, `Geometry/PlaneColoring` and `MeasureTheory/CompactFactors`;
  no other library besides Mathlib), found no `sorry`, `admit`, `axiom`, `native_decide` or `implemented_by` in them,
  and compiled them against our Mathlib build (18 minutes, no error). We then stated the theorem ourselves, without
  its definitions, `¬ ∃ c : ℂ → Fin 5, ∀ p q : ℂ, ‖p − q‖ = 1 → c p ≠ c q` (and the same for any `k ≤ 5` colours),
  proved it from theirs, and `#print axioms` lists only `propext`, `Classical.choice` and `Quot.sound`. The procedure
  is in `lean/external/openai-five/` (not part of the build of `lean/`).
- **What it changes here.** The README and the introductions of the six papers now say that `χ(ℝ²)` is 6 or 7, and the
  section on six becomes the search for an explicit graph, which is still open. By compactness some finite
  unit-distance graph has no proper 5-colouring; moving its vertices to real algebraic points that keep its unit
  distances (Tarski–Seidenberg) gives a real number field `F` with `χ(F²) ≥ 6`, a question of
  `notes/local_colourings.md` §5 until now; by that section such an `F` has no non-split place with a 5-colourable
  local plane. `χ_B(ℝ²)` and `χ_hom(ℝ²)` (`notes/rigidity.md` §7) are at least 6 as well. Nothing proved in this
  repository is contradicted: our theorems concern planes over number fields with at most five colours, and the
  conditional statements of the notes had hypotheses that are now known to fail.
- **Also relevant.** Family 155: a finite tile of `ℤ³` that tiles but has no fully periodic tiling (also formalized;
  we have not rebuilt it). With it, the proposition "aperiodic colourings" of `papers/winding` holds for `Γ = ℤ³`, the
  least possible rank (a tile of `ℤ²` always tiles periodically, by Bhattacharya). Families 157 (Hadwiger's conjecture
  on clique minors, a different problem), 167 (counting unit distances) and 172 (Euclidean Ramsey configurations) are
  related but change nothing here; we found nothing on number-field planes, circular chromatic numbers or the other
  questions of this repository.

## Six colours on the ruler-and-compass plane (9 October)

- **Result.** OpenAI's proof that `χ(ℝ²) ≥ 6` works over the constructible numbers `E_c`, the smallest subfield of ℂ
  closed under square roots. Every 5-colouring of the points of the plane constructible with ruler and compass gives
  the same colour to two points at distance 1. Formally verified in Lean: the theorem
  `sqrtClosure_plane_not_five_colourable` states it with the field written out, and its axioms are `propext`,
  `Classical.choice` and `Quot.sound`. The proof is OpenAI's. Ours are the change of field, the observation that square
  roots suffice, and the formal check. OpenAI's paper does not state this. A web search on 9 October found no
  statement of it elsewhere, and the openai/math repository has not changed since 7 October.
- **Why it was worth trying.** OpenAI's transfer theorem uses only a colouring of the algebraic points: their Lean type
  of colourings is `E → Fin k` with `E` the algebraic numbers. So any smaller countable field with the properties the
  proof uses gives a stronger theorem. A colouring of a larger plane restricts to a smaller one, so a smaller field
  means a stronger statement.
- **What the proof uses of its field** (`notes/six_over_fields.md`):
  1. `E` is countable, algebraic, closed under conjugation, and contains `i`;
  2. `F = E ∩ ℝ` is closed under square roots of nonnegative elements;
  3. the unit circle `K` of `E` is divisible: in Lemma 2.4, and in Lemma 3.2 through the power maps of the multiple
     averages.
- **Three fields, in order.**
  - The numbers expressible by radicals (`solvableByRad ℚ ℂ`): `K` is still divisible, so only the field interface
    changed. A new `Field.lean`, with ten files adapted.
  - The origami numbers (square and cube roots): exponents of the form `2^a 3^b` suffice. Lemma 2.4 needs only an
    element of order 2, the rotation `−1`. A new lemma, `finite_image_involution`, handles it: a finite image of a
    commutative group in which every element is a square kills every element of order 2. In our origami version the
    triple average at the exponents 0, 1, 2 is shifted by 1, to 1, 2 and 3, which cube roots allow.
  - The constructible numbers (square roots only). Here `u ↦ u³` is not onto `K`: angle trisection; for example
    `(3 + 4i)/5` has no constructible cube root. So the triple average had to change. Since `U_u` is unitary and
    commutes with the projection (and is multiplicative), the average at 0, 1, 2 equals the average at −1, 0, 1. There the fixed middle factor
    is handled apart:
    - a term whose only centred factor is the middle one projects to zero;
    - the other terms reduce, on the relative product, to the two exponents ±1, whose difference is 2.

    Two new Lean lemmas do this, `centered_conditional_mean_zero_fixed` and `conditional_multiple_mean_zero_fixed`.
- **Lean.** The first build of the constructible case failed in `Energy.lean`, on two errors of form:
  - an application of `Family.const … * …` needed a type ascription;
  - a rewriting lemma was stated for families over `X` only, and the product of the projections lives over `Y`.

  Both were fixed, and nothing in the mathematics changed. Then the build passed: 72 modules, none failed (OpenAI's 70,
  `Field.lean` and the statement file), each taking about 10 to 100 s. Then three more checks:
  - **Clean rebuild.** A fresh copy of OpenAI's sources was patched and built into an empty directory with
    `build_closure.py`: 72 modules, none failed, in 1 174 s on 2 cores. The compiler printed three linter warnings
    about style, in `Field.lean` and `Basic.lean`, and no error.
  - **Kernel replay.** `leanchecker` replayed all 72 modules of the clean build in the kernel. Every one exited 0, in
    687 s in all.
  - **Referee.** A separate agent read the paper, the patch and the note, and found no mathematical error. It
    corrected two descriptions of the code:
    - OpenAI's formalization chooses its shift using that every power map is onto; it does not "add 1";
    - the second use of the involution lemma is in `wild_line_null`.

    It also asked for clarifications: the use of `L = √(AB)` in Lemma 3.3, the ergodicity of `R`, and the wording of
    the Corollary. All are applied to the note.
- **Consequences.**
  - By de Bruijn–Erdős, some finite unit-distance graph with constructible coordinates has no proper 5-colouring.
    Its coordinates lie in a field obtained from ℚ by finitely many square roots. We know of none.
  - The planes over ℚ(√2, √3) and ℚ(√3, √11) have chromatic number 4. Along a suitable tower of square roots over
    ℚ(√2, √3), one that eventually contains the coordinates of such a graph, the chromatic number rises to at least 6
    at some finite stage. We do not know which.
  - The method needs `F` Euclidean, and the real constructible numbers form the smallest Euclidean field. So `E_c` is
    the end of this road. The Pythagorean closure of ℚ, or any explicitly given field of finite degree, would need a
    different argument.
- **Files.**
  - `notes/six_over_fields.md`.
  - `lean/external/openai-five/fields/`: the three patches against openai/math `fd4aeeb2`, the three statement files,
    `build_field.sh` and a copy of OpenAI's Apache 2.0 licence.
  - README, `lean/README.md`, `notes/README.md`, CHANGELOG.

## The ruler-and-compass result: the finite form in Lean, and a short paper (9 October)

- **Finite form.** `ConstructibleFinite.lean` proves `sqrtClosure_finite_set_not_five_colourable`: some finite set of
  constructible points has no proper 5-colouring. It is derived from the infinite statement with Mathlib's compactness
  theorem `SimpleGraph.nonempty_hom_of_forall_finite_subgraph_hom`, which gives homomorphisms to the complete graph on
  `Fin 5`. The axioms are `propext`, `Classical.choice` and `Quot.sound`, and `leanchecker` passes. A first attempt
  destructured an existential inside a definition, which Lean rejects; `Classical.choose` fixed it.
- **Paper.** `papers/ruler-compass/` is a draft, *The ruler-and-compass plane is not 5-colourable* (four pages, five
  after the review below). Its two lemmas are the order-2 lemma and the triple average at the exponents −1, 0, 1. It
  also describes the formal proof, states the limit of the method, and lists two open questions: the Pythagorean
  closure of ℚ, and how many square roots a field needs before its plane stops being 5-colourable. OpenAI is credited
  for the proof.
- **Paper referee.** A second AI-assisted reading, of the paper itself, found no mathematical error in the proof of
  Theorem 1, and confirmed Lemmas 3 and 4. It found one wrong side claim, which also stood in the previous entry: that
  any shift of the exponents 0, 1, 2 needs cube roots.
  - This holds for the formalization's single shift, with every shifted exponent onto.
  - It fails for the paper's argument read closely. The shift at (3.9) can be chosen for each term, and the proof of
    (3.5) needs surjectivity only at the centred factor's exponent and at differences. Shifting by 1, or by −3 when
    the centred factor sits at exponent 2, needs only `±1, ±2`.

  So "the triple average had to change" in the previous entry is too strong: it had to change in the formal proof.
  The exponents −1, 0, 1 are one convenient way to do it, and need no shift at all.

  The other findings were wording and faithfulness, and all are applied to the paper and the note:
  - the proof goes through OpenAI's Proposition 4.2 and Theorem 1.4, not their Theorem 1.3 as a whole;
  - the origami and radical cases had incremental builds only;
  - the Lean lemmas are stated for invariant means;
  - Mathlib was prebuilt and not replayed.
- **Script test.** `build_field.sh origami` ran from scratch as a test of the published script, with one job: 72
  modules built, none failed, in 1 550 s, and the axioms are as above. The script was edited while that run was in
  progress (to add the finite form), so the run ended with a shell syntax error after printing the axioms. The edited
  script passes `sh -n`. The final script was then run from scratch on the constructible field, with two jobs: 72
  modules built, none failed, in 1 196 s; it printed the axioms of the three theorems (the same three axioms) and
  exited normally.
- **Search path.** The clean builds and the first replay ran with the unpatched build on the search path, after the
  new directory. `build_closure.py` compiles a module only after every module it imports is in the new directory, and
  all 111 import lines of the patched sources are plain `import` lines that its pattern reads, so the unpatched files
  were never read. To make sure, the build of the script test was replayed with a search path of that build and
  Mathlib only: `leanchecker -v` exited 0 on all 72 modules (627 s in all) and on `ConstructibleFinite.lean`.


## Every Euclidean field, and where the method stops (9 October)

- **Euclidean fields.** Every Euclidean field `F` contains a copy of the real constructible numbers `F_c`: they are
  the union of a chain of square-root extensions with positive radicands, and an order-preserving embedding extends
  along each step to the positive square root in `F`. So `E_c = F_c(i)` maps into `F²`, keeping the pairs at distance
  1, and the plane over every Euclidean field, Archimedean or not, has no proper 5-colouring (Corollary 5 of
  `papers/ruler-compass/`, on paper).
- **Referee of Corollary 5.** No mathematical error. One overclaim in the draft, corrected before publication: it
  said that for Euclidean fields that are not real closed the corollary needs Theorem 1. The Euclidean closure of
  ℝ(t) is a counterexample, since it contains ℝ. The dividing line is whether `F` contains a copy of the real
  algebraic numbers: then OpenAI's proof, which already excludes the algebraic plane, gives the corollary by the same
  embedding, with no need for Tarski's transfer; if not, as for `F_c`, the corollary rests on Theorem 1. The other
  findings (the full sign rule, `E_c = F_c(i)`, embedding all of `E_c` instead of a finite set, notation) are applied.
- **The Pythagorean closure.** Over the smallest subfield `P` of ℝ closed under `√(a² + b²)`, the analogue of
  OpenAI's rigidity theorem (their Theorem 2.3, used only in the proof of Proposition 4.2) is false. `P` is totally
  real, so `√2 ↦ −√2` extends to an embedding `σ: P → ℝ`; the characters `z ↦ e^{iξ·σ(z)}` form a copy of ℝ² in the
  dual group on which `K` acts by rotations, and the uniform measure on a circle there is `K`-invariant, gives the
  continuous characters measure zero, and has Fourier coefficient `J₀(ρ) ≠ 0` at every `u ∈ K`. So the first step
  cannot be run over `P` as it stands. For Euclidean subfields of ℝ the construction gives nothing, since their only
  real embedding is the inclusion. Whether the plane over `P` is 5-colourable stays open. Refereed once (correct;
  presentation fixes applied).
- **The six-witness kissat run.** The 48-hour kissat run on the W-growth instance `r20_w3` (7 200 points, the
  `{1, d, d′}`-graph at the orbit `(14 ∓ 2√33)/3`, 36 000 variables, 288 993 clauses) ended after about 2.6 hours:
  satisfiable. The model satisfies every clause (checked separately), so this graph is 5-colourable and is not a
  witness. The growth was resumed from it with that colouring (R = 20, near weight 3, kissat 12 hours per hard step).
- **Full test suite on a fresh clone.** Started at 15:10 UTC on a clone of the published head `99dd1b05`, with the
  slow tests and drat-trim; the result goes in the next entry.


## χ(ℝ²) is 6 or 7, in the statement of formal-conjectures (9 October)

- **The statement.** Google DeepMind's formal-conjectures states the bounds of Erdős Problem 508 for
  `χ(ℝ²) = SimpleGraph.chromaticNumber (UnitDistancePlaneGraph Set.univ)` on `EuclideanSpace ℝ (Fin 2)`. On 9 October
  (commit `b3f26411`) `HadwigerNelsonAtLeastThree` had a proof there, `HadwigerNelsonAtLeast4` pointed to an outside
  formal proof, and `HadwigerNelsonAtMostSeven` and `HadwigerNelsonAtLeastFive` were `sorry`. We found no formal proof
  of `χ(ℝ²) ≤ 7` elsewhere.
- **χ(ℝ²) ≤ 7.** `lean/PlaneSeven.lean`, a brick colouring: in units of 7/10, row `j` is `j ≤ y < j + 1`, brick `i` of
  row `j` is `i ≤ x − (11/20)j < i + 1`, colour `i + 3j` mod 7. One brick has diameter below 1 (`0.49 + 0.49 < 1`).
  Two bricks of one colour in the same row are at least six bricks apart; in adjacent rows the colour forces the
  column difference to be at least 3 or 4 bricks in the direction that matters, and the gap is at least 1.45 bricks,
  that is 1.015; two rows apart the horizontal gap is at least 1.1 bricks and the vertical gap at least one, so the
  distance exceeds `√(0.77² + 0.7²) ≈ 1.04`; three rows apart the vertical gap alone is 1.4. In Lean the arithmetic is
  one lemma (`brick_key`) on reals and integers: `omega` splits the row and column differences, `linarith` and
  `nlinarith` give the gaps. The copied definition differs from formal-conjectures' only in writing `Dist.dist` and
  `_root_.dist_comm`, because under `import Mathlib` the bare names inside `namespace SimpleGraph` mean the graph
  distance. Built in 29 s; axioms `propext`, `Classical.choice`, `Quot.sound`; `leanchecker` passes.
- **6 ≤ χ(ℝ²) there.** `lean/external/openai-five/PlaneSixOrSeven.lean`: a 5-colouring of the graph composed with
  `Complex.orthonormalBasisOneI.repr` (a linear isometry `ℂ ≃ ℝ²`) is a 5-colouring of `ℂ`, which OpenAI's
  `no_proper_five_coloring` excludes; then `χ(ℝ²) = 6 ∨ χ(ℝ²) = 7`, and the statements at least five and at least four.
  Same three axioms; `leanchecker` passes. Both files were rebuilt from the repository copies.
- **Not done.** We built against Lean 4.34.1 and Mathlib d13f23b7, not formal-conjectures' Lean 4.33.1 and Mathlib
  `0df444a3`, and have not proposed anything to that repository.


## The six-colour search, 9–10 October: what closed

No 6-chromatic graph. The items below are what the searches settled; every negative result was checked as stated.

- **Full test suite on a fresh clone.** The run started in the previous entry passed: 1 222 tests in 4 h 05 min, return
  code 0 (published head `99dd1b05`, slow tests and drat-trim included).
- **The W-growth, second hard step.** Resumed from the 7 200-point colouring, the growth reached 7 660 points (314 868
  clauses), where its own solvers stalled. kissat with seed 7 found a 5-colouring after about 4.2 hours; it satisfies
  every clause (checked separately), so this graph is 5-colourable too, and the growth resumed from it. The instance
  is not 5-colourable for a trivial reason: its unit edges alone admit 4 160 coset colourings (homomorphisms `ψ` from
  the group generated by the edge vectors to `ℤ/5` with `ψ(u) ≠ 0` on every unit vector), but with the `d`- and
  `d′`-edges (308 directions, rank 12) there is none.
- **No forced pair at any distance in the route-1 seed.** In the 6 177-point graph over
  `ℚ(√−3, √−7, √−11, √−247)` that seeds route 1 (38 087 exact unit edges), each of the 8 534 133 non-adjacent pairs at
  distance between 1/2 and 2 is coloured differently by one of 14 proper 5-colourings from tabu search (pairs left
  after 1, 2, …, 14 colourings: 1 708 287, 345 750, 73 323, 15 667, 3 743, 1 040, 317, 135, 45, 18, 15, 8, 5, 0). So no
  pair at those distances has the same colour in every 5-colouring of this graph.
- **Route 1 closed.** Its measure `m` is the fewest pairs at the distances `d` with `d² = (9 ∓ √33)/6` whose addition
  as edges leaves no 5-colouring. Shrinking by deletion gave 39 pairs at 6 177 points and still 39 at 13 177 points,
  after six growth steps; the route needed `m` to halve with each doubling. The 39 pairs are certified on the seed
  itself (kissat, drat-trim): a 39-fold disjunction, not a 6-chromatic graph. Deletion bounds `m` only from above; a
  hitting-set computation over sampled colourings gives `4 ≤ m ≤ 39` for the pool of all 46 854 such pairs (no 3 pairs
  meet the alike sets of 400 colourings, by exhaustive search) and `10 ≤ m ≤ 114` for the 495-pair pool of the
  witness `W` (exact hitting-set optimum on 703 colourings).
- **Sticky pairs closed.** Over 160 kissat colourings of randomly permuted formulas, no non-adjacent pair of the
  6 080-point seed has the same colour in more than 64 % of them (mean 20 %); an earlier tabu sampler had overstated
  this (up to 77 %). For each class of sticky pairs (one exact distance, one number of common neighbours) a single
  proper 5-colouring splits every pair of the class at once; for the 8 779 pairs at distance 2 with one common
  neighbour kissat needed 4 435 s, and that colouring was rechecked in exact arithmetic. Three rounds of gluing
  symmetric copies along the stickiest pair raised its rate to 0.55 at most, below the seed's own 0.64.
- **Cyclotomic integers closed.** For every `n` from 3 to 42 the unit-distance graph on `ℤ[ζ_n]` is 5-colourable.
  In the CM field `ℚ(ζ_n)` an algebraic integer of absolute value 1 is a root of unity, so this graph is the Cayley
  graph of `ℤ[ζ_n]` with the roots of unity as steps. Reduction modulo a prime ideal maps it onto the Cayley graph of
  the residue field with the image of the roots of unity as steps, and a 5-colouring of that finite graph (found by
  tabu search) pulls back. For prime powers `n` the image is a cycle or a single edge; the largest residue fields
  needed are `𝔽_{7⁴}` (`n = 35`) and `𝔽_{3⁶}` (`n = 42`). So no 6-chromatic graph has all its vertices in `ℤ[ζ_n]`
  for `n ≤ 42`.
- **Topology gives 3.** The neighbourhood complex of the 803-vertex 5-chromatic graph (`five_247_c`) has
  `H̃₁(N(G); 𝔽₂)` of rank 33, so it is not simply connected and Lovász's bound `χ ≥ conn N(G) + 3` gives only 3.
- **Near-unit grids.** On the points of a square grid of step 1/10 within radius 1.6 (931 points), joining pairs at
  distance in `[1 − ε, 1 + ε]`: 5-colourable for `ε = 0.03` (tabu search), undecided for `ε = 0.05`, and not
  5-colourable for `ε = 0.1` by CaDiCaL in 261 s (not certified). These are not unit-distance graphs, and we found no
  way to pass from them to one.
- **Two forbidden distances.** A literature check found no finite plane graph with edges at two distances `{1, d}`
  and chromatic number 7; Chybowska-Sokół, Junosza-Szaniawski and Węsek (arXiv 2201.04499) state it as open. The two
  graphs of De Neve et al. (Monthly 2025; `d = √3`, 33 vertices, and `d = (√6 + √2)/2`, 117 vertices) were rechecked
  in exact arithmetic: not 5-colourable, 6-colourable. Small probes (triangular-lattice graphs with distances
  `{1, √n}`, `n ≤ 28`, and balls in `ℤ[ζ₅]` with `{1, φ}`) are all 6-colourable.

## Measurable density bounds hold for all colourings: forbidden distances (10 October)

While reading OpenAI's Section 4 for the six-colour search, we noticed that their transfer (Theorem 1.3: a proper
`k`-colouring of the plane exists if and only if a weak measurable one does) never uses that the forbidden distance
is 1, nor that a colouring has finitely many colours rather than being fractional. Run with the circles of radii
`d ∈ D` for a countable set `D` of algebraic distances, and with one indicator function in place of the colour
classes, it gives `χ(ℝ², D) ≥ 1/m_D(ℝ²)` and `χ_{f,0}(ℝ², D) ≥ 1/m_D(ℝ²)`, where `m_D` is the largest density of a
measurable set avoiding `D`; for finite `D` the fractional chromatic number of the whole plane equals `1/m_D`
(translates of a periodic set). The hard input stays OpenAI's rigidity theorem (their Theorem 2.3). Write-up:
[`notes/forbidden_distances.md`](../notes/forbidden_distances.md) and
[`papers/forbidden-distances/`](../papers/forbidden-distances/README.md).

- **Consequences.** `χ_f(ℝ²) = 1/m₁(ℝ²) ∈ (4.0485, 4.36)`; `f(n)/n → m₁(ℝ²)` for the least independence number
  `f(n)` of an `n`-point unit-distance graph; `χ(ℝ², {1, 2}) ≥ 7`, `χ(ℝ², {1, √3}) ≥ 7`, `{1, 11/6}` needs 8,
  `{1, 40}` needs 9, `{1, 100}` needs 10; `k` integer distances can force more than `4.0485^k` colours, in the plane
  and in space, against Erdős's expectation of polynomial growth (Erdős Problem #706). The density bounds are linear
  programs of Oliveira Filho and Vallentin, with clique inequalities for `{1, 2}` and `{1, √3}`, certified by three
  programs (`data/forbidden_distances/`), and theorems of Bukh and of Ambrus et al.
- **A wrong number, caught.** A floating-point run of the clique program for `{1, 2}` first gave 0.15. Its function
  `g` was nonnegative only on the sampled range of `t` (it had `z₀ < 0`, so it is negative at infinity) and used a
  clique point almost at a vertex. We stopped its certification and discarded the run before anything was
  claimed. With `z₀ ≥ 0` required and `t` sampled up to 400 the certified bound is 0.159222, still below 1/6.
- **First referee** (the transfer theorems): correct with minor gaps. Among its findings: the headline inequality
  `4.0486 < 1/0.2470` was false (`1/0.2470 = 4.04858…`); our `χ_f(ℝ²)` was Matolcsi et al.'s `χ_{f,0}(ℝ²)`, which led
  to proving the equality for the whole plane too; the equality of densities over discs and over squares was missing.
- **Second referee** (corollaries, certificates, literature): no mathematical error and every certificate valid,
  checked with two programs of its own. **Withdrawn:** the claim that the draft refuted Conjecture 1 of Matolcsi,
  Ruzsa, Varga and Zsámboki first. Dúcz and Varga had already disproved it (arXiv:2606.28157, 26 June 2026,
  `χ_f(ℝ²) > 4.0007`), and Davies proved the analogues of the exponential-growth statement in dimension at least 4
  on 8 October (arXiv:2610.12301), by a different method. The novelty is now stated relative to both;
  the measurable precedents of Oliveira Filho and Vallentin are credited; Erdős's question is quoted from the
  original (Combinatorica 1981). The referee also pointed out that `{1, 2}` was still listed at 6 in the note's table
  although our own certificate gave 7, and that the tool gives `{1, 100}` at 10.
- **Code.** The clique check of `certify_lp2.py` and `check2.py` went through numerical identification
  (`nsimplify`); it is now exact (minimal polynomial; symbolic simplification), and the distances and radii are
  enclosed in Arb from their exact expressions rather than from 50-digit decimals. The comment "`|J_α| ≤ 1/√2` for
  `α > 0`" was false for small `α` (only `α = 1` is used; DLMF 10.14.1 gives it for `α ≥ 1`). A third checker,
  `check3.py`, adapted from the referee's, encloses `g` over whole intervals with exact `ℚ(√3)` clique geometry. All
  eight certificates pass all three programs, and `certify_lp2.py` rebuilds each byte for byte.
- **Open.** An explicit finite graph for any of these bounds; the threshold `d₀` beyond which `{1, d}` needs 17;
  a formal proof of the generalised transfer (OpenAI's Lean files would need the radius as a parameter). A third
  reading of the final version is under way.

### Third referee, and three or four distances (10 October, afternoon)

- **Third referee** (version 3 of the paper, with a checker of its own): no mathematical error. The new material — the
  limit `f(n)/n → m₁(ℝ²)`, the identity `sup χ_f = m₁^{−k}`, the rounding to integers in the many-distance corollary,
  the bounds on Erdős's `L₂(r)` — checked line by line against the sources. **Corrected:** Croft's density is
  `0.2293647…` (the tortoise with apothem `0.48277`; 1/δ = 4.3598682, as in Matolcsi et al.), so the bound
  `m₁ ≥ 0.229365` we had copied from the literature was rounded up; it is now `0.229364`, and the upper bound
  `χ_f(ℝ²) < 4.36` is unchanged. **Credited:** `f(n) ≥ m₁n` is the classical averaging bound `m₁ ≤ α₁`; only the limit is
  new. **Retitled:** the paper now says "with algebraic forbidden distances", since the inequality probably fails for
  some algebraically independent distances. Smaller findings applied: the Parts reference, the paraphrase of Oliveira
  Filho–Vallentin §4, which inputs involve a distance, finite versus bounded `D`, the `2π` in the Fourier
  normalisation, citations (Erdős 1987, Naslund 2023, Problem G11 as quoted by Bukh), and the checkers, which used
  `assert` and exited 0 when the bound failed (now explicit checks, a non-zero exit code, and tests with broken
  certificates).
- **Three and four distances, explicitly.** A cutting-plane version of the linear program (`lp_multi.py`) and the same
  certification give `χ(ℝ², {1, 40, 1600}) ≥ 22`, `χ(ℝ², {1, 10, 100, 1000}) ≥ 26` and `χ(ℝ², {1, 100, 10⁴}) ≥ 27`
  (bounds 0.046389, 0.039641, 0.037168; `certify_lp2.py` with up to six million rigorous steps, and `check3.py`). The
  certifier's step no longer goes through a denominator bound of `10⁸`, so it can take the tiny steps these need; the
  eight earlier certificates are rebuilt byte for byte. Adding triangle cliques at every scale moved the floating-point
  value for `{1, 10, 100}` only from 0.0769 to 0.0743, so we did not pursue it.

### Two scales, the transfer in Lean, and two more certificates (10 October, afternoon)

- **The transfer in Lean.** A Lean agent generalised OpenAI's formal transfer to a set `D` of positive real algebraic
  distances: four new files on top of their library (`lean/external/openai-five/distances/`), standard axioms only,
  built from source with only Mathlib on the path (twice, the second time with the build script on a fresh copy of
  OpenAI's sources) and replayed by `leanchecker` (37 modules). The statement used later — pairwise disjoint
  measurable sets avoiding `D` with conull union — is proved there.
- **Two scales.** The density bounds can never exceed the fractional chromatic number, and for two distances
  `χ_f(ℝ², {1, N}) ≤ m₁^{−2} < 19.01` for every `N`. Using OpenAI's theorem a second time, as a statement about finite
  graphs, at the small scale, and densities at the large one: in every disc of a fixed radius at least six colour
  classes have density bounded below (a finite non-5-colourable unit-distance graph fits in the disc), and at the
  scale `N` these classes behave like a 6-fold colouring of the plane. The smoothing step is a Plancherel estimate:
  the `R`-averaged density of a set avoiding `N` has pair density at distance `N` at most `√(R/(πN))`. Result:
  `χ(ℝ², D₁ ∪ N·D₂) ≥ χ_c(ℝ², D₂)` for large algebraic `N`, `c = χ(ℝ², D₁)` (the lower half of a geometric
  Geller–Stahl formula), hence `χ(ℝ², {1, N}) ≥ 25` for all large `N`, and 102 and 413 for three and four distances;
  `L₂(r) > 1.48·4.0486^r`. The first draft used fractional weights; the `c`-fold form came an hour later, with a
  simpler proof, and both were refereed. With explicit inputs the proof is effective: de Grey's 1581-vertex graph
  (radius 2.27 about one vertex) and the Moser spindle give `χ(ℝ², {1, N}) ≥ 18` for every algebraic `N ≥ 10^25`;
  the 607-vertex graph of Bellitto, Pêcher and Sédillot (`χ_f ≥ 3.8991`) gives 20 for `N ≥ 10^34`.
- **Fourth referee** (version 5): Theorem C correct as stated, and so are its strong form, the explicit pairs, the Lean
  paragraph and the 48-colour certificate (checked with a checker of a different design: point evaluations plus a
  rigorous bound on `g″`, 108 726 intervals; the true minimum of `g` is `9.89·10⁻⁵`). The smoothing inequality holds
  with room: its true supremum is 0.775, not 1. A literature search found no two-scale bound and no bound above 6 for
  any pair before this paper. **Corrected attribution:** the first pair known to need 6 colours is the golden-ratio pair
  `{1, (1+√5)/2}` (Owings, Tetiva and Huddleston, Amer. Math. Monthly 2008, as reported by Chybowska-Sokół et al. and
  De Neve et al.); our introduction had omitted it and described Parts's small graph as a `{1, 2}`-graph. Other fixes:
  the Lean paragraph now names the declarations and says what is not formalized; Geller–Stahl cited; `6.75·10²⁴`, not
  `6.76`; the Bellitto–Pêcher–Sédillot bound cited as their weighting (their §4.4 heading has the inequality
  reversed). Our program gives only 0.1769 for the golden-ratio pair, so no 7 there.
- **Certificates.** `χ(ℝ², {1, 30, 900, 27000}) ≥ 48` (`certify_lp2.py`, 25.5 million steps, and `check3.py`; rebuilt
  byte for byte) and `χ(ℝ², {1, 1000}) ≥ 12` (all three checkers), the best certified pair. `{1, 10000}` gives 12 too
  (0.084601). **Not added:** five distances `{1, 10, …, 10⁴}`: the float program gives 0.020324, below `1/49`, but the
  certified bound is 0.0204217, so only `χ ≥ 49`; and `{1, 20, 400, 8000}` (0.026055, `χ ≥ 39`), dominated by the 48.
- **Session restart** at 12:37 UTC: background jobs started from the session stopped (certifications, the build-script
  test, the referee); the detached solvers survived. Everything was restarted and finished.

### Uniform bounds for two distances (10 October, evening)

- **The question.** Every bound above 6 for a pair `{1, d}`, ours included, was for one value of `d`. Can one
  certificate serve a whole range of `d`?
- **Intervals.** On a box `[a, b] × [t₀, t₁]` the argument `dt` lies in `[a t₀, b t₁]`, so the enclosures of `J₀` used
  for single certificates extend to intervals of `d`. A first run covered `[6.53, 21.5]` with 81 intervals for 7
  colours, `[12.05, 57]` with 116 for 8, and similar ranges up to 12 colours, joined to two-region tail lemmas (all
  `d ≥ 21.5, 57, 143, 400, 1420, 9500` and `3.4·10⁶` for 7 to 13 colours).
- **One certificate per half-line (Lemma 18).** While testing the second checker, two "broken" certificates turned
  out to be valid: the coefficients found for `d ∈ [7, 7.1]` work for every `d ≥ 7`. The reason is
  `J₀(x) ≥ −min(0.4028, √(2/(πy)))` for all `x ≥ y`: with `y = Dt` this bounds `z₂J₀(dt)` below for every `d ≥ D` at
  once, and leaves an inequality in one variable. Its thresholds, 6.52, 12.3, 24.3, 52.9, 140.2, 601 and 54 300 for 7
  to 13 colours, are within a few percent of the program's own (6.503, 12.03, 23.87, 52.85, 139.9 and 599.2 in
  floating point), so the interval certificates are kept only for `[1.75, 1.93]`, `[1.83, 1.855]` and
  `[12.05, 12.3]`. The threshold for 13 fell from `3.4·10⁶` to 54 300.
- **The limit.** As `d → ∞` the program's value tends to `μ₀²/(1 + μ₀)² = 1/12.13…` (`μ₀ = −min J₀`); two of its
  constraints show it stays above `1/12.2` for `d ≥ 20`, so two distances give at most 13 colours this way.
- **Second checker.** Its first version swept with a global Lipschitz bound and took tens of minutes to reject a
  broken certificate (its steps shrink geometrically near a negative region); the published version looks for a
  counterexample in floating point first, confirms it in Arb, and bisects boxes in `t` and `d`. It rejects a dip of
  `−10⁻⁵` that the floating-point scan misses (the slow test).
- **Explicit graph: negative (worker R).** No finite `{1, d}`-graph with independence ratio below `1/6` was found;
  the best checked ratio is 0.2451 (1489 vertices, `ℚ(ζ₁₂)`). Rank-4 lattices are either killed by an exact gate (a
  place, a map to `ℤ/N`, a circle colouring of density at least `1/6`) or have linear-programming value above 0.2;
  the only lattice below `1/6` has covolume `1.6·10⁻⁷`, so a useful window would have about `10⁸` points.
- **Incident.** A floating-point sanity check allocated 14 GB, and the out-of-memory killer stopped the
  `drat-trim -L` run of the second certification of the `ℚ(√35)` witness after two hours (the first certification,
  `drat-trim -l` and `check_witness.py`, had passed). Part (b) was restarted at 15:28 UTC.
- **Fifth referee** (version 6), with its own checker (integer interval arithmetic, its own series for `J₀` and `J₁`,
  Taylor models; no code or Bessel routine shared with ours): no mathematical error; all ten certificates verified,
  the smallest margin `min h ∈ [2.50, 2.79]·10⁻⁷` (13 colours, `D = 54 300`); all seven tails rebuilt byte for byte;
  no earlier bound of 7 for a pair (Chybowska-Sokół, Junosza-Szaniawski and Węsek record it as open). Applied: the
  measurable clause is argued (and its novelty limited to the explicit thresholds: Oliveira Filho–Vallentin had 8 for
  one pair, Bukh's theorem 14 or more beyond an unspecified threshold); the remark states `d ≥ 20` and proves, with the
  referee's explicit certificates, that the limit `1/12.13…` is attained; "each step by a single certificate" is
  restricted to `d ≥ 12.3`; crossings are "from about … on", and the 13-colour crossing lies between 50 000 and
  54 300. Not applied: its optional strengthening of the remark to `d ≥ 1.33` (with `|J₀''| ≤ 1/2`).

### Unit triangles and Moser spindles: fourteen colours for two distances (10 October, night)

- **Configurations in the uniform certificates.** Proposition 17 allows any finite configuration `W` with at most `α`
  points pairwise at allowed distances: `Σ_{w∈W} f(|w − p|) ≤ αδ` (Keleti, Matolcsi, Oliveira Filho and Ruzsa,
  Lemma 3.2(2)). A unit equilateral triangle (`α = 1`) and a Moser spindle (`α = 2`: among any three of its seven
  points two are at distance 1) do not depend on `d`, so their terms fit Lemma 18 unchanged: `h(t) = S(t) − z₂e(Dt)`
  with `S` containing them. The linear program is offered triangle positions `o = i/25` (`|i| ≤ 40`) and spindle
  points `(i/10, j/10)` (`i, j` odd from −7 to 21) and uses 1 to 3 of each.
- **Thresholds.** With triangles alone (first step of version 7): 7, …, 13 colours from `d ≥ 5.85, 10.73, 20.13,
  40.23, 90.73, 263, 1552`; the program's value at `D = 10⁸` is about `1/12.80`, near `0.287119 · 0.271823 = 1/12.81`,
  so triangles alone do not reach 14. With spindles as well the one-distance value drops from 0.271823 to 0.262476,
  below the 0.2678 needed for 14, and the certified thresholds are `5.82, 10.5, 18.9, 35.7, 73.6,
  181, 655, 25 700` for 7, …, 14 colours (floating-point crossings about 5.797, 10.42, 18.81, 35.53, 73.36, 179.5, 652.6 and 25 590). Intervals with
  triangles: 7 colours on `[1.72, 2.04]` (51 intervals, containing `√3`, `(√6+√2)/2` and `2`) and 8 on
  `[1.82, 1.89]` (14). So `{1, 40}`, `{1, 100}`, `{1, 1000}` need 10, 11, 13 colours.
- **The limit.** The construction of the remark after Lemma 18, with a one-distance certificate of value `v`, gives
  bounds tending to `v·μ₀/(1 + μ₀)`; with triangles and spindles this is `1/13.27` (floating point: about
  `1/13.20` at `D = 10⁷`). Fifteen colours would need `v < 0.2488`; Keleti et al. reach 0.26305 with spindles
  alone and 0.258795 with further inequalities, so 15 needs configurations beyond theirs.
- **A correction before publication.** A number carried over from an earlier exploration put the one-distance value
  with triangles at 0.268373; recomputed before it went into the paper, it is 0.271823 (same with finer grids and
  envelope rows at `T = 400` and `1000`).
- **Checks.** Both programs accept all ten certificates (`check_uniform.py` recomputes every radius from `o` and every
  spindle distance from the points of `M`, built by complex multiplication); the 14-colour margin is thin
  (`0.0769214 < 1/13 = 0.0769231`). The test suite gained spindle corruptions (a negative, a missing and a moved
  spindle); a moved triangle in the 8-colour tail turned out still valid (both programs agree), so that corruption
  now moves a triangle of the 9-colour tail.
- **Memory.** The second certification of the `ℚ(√35)` witness (`drat-trim -L`, 10.2 GB) was killed by the
  out-of-memory killer again at 18:27 UTC, together with the threshold runs: its 3.8 GB LRAT output sat in
  `/dev/shm`, which counts against the same 14.3 GB limit. Part (b) now streams the proof: CaDiCaL 2.1.3 writes a
  binary LRAT proof into a FIFO and `cake_lpr` reads it from there, so no proof file is stored.
- **Sixth referee** (version 7), with its own checker (integer interval arithmetic, its own series for `J₀` and `J₁`,
  second-order Taylor models; no code or Bessel routine shared with ours): no mathematical error. All ten certificates
  verified; the thinnest is `tail_k14.json` (bound `1.75·10⁻⁶` below `1/13`, `min h ∈ [5.95, 6.62]·10⁻⁷`; accepted with
  `z₀` lowered by `5·10⁻⁷`, rejected at `7·10⁻⁷`); the eight tails rebuilt byte for byte; `α(M; {1, d}) = 2` checked
  exactly for every spindle distance `d`. Applied: the value of a certificate in the remark is `z₀ + Σ α_c y_c`; the
  limiting construction states what it needs of `Q` (`Q ≥ 0`, `Q(0) = 1`, `Q ≥ 1 − Ct²`); "14 colours for all large
  `d`" rests on the rigorous `S/S(0)` of `tail_k14.json` (value 0.267887 < 0.267894) instead of the floating-point
  0.262476; 0.26305 of Keleti et al. is numerical; Corollary 4 points to Theorem 5; the caption no longer calls 13.27
  the program's limit; the single-`d` window includes "from about 5.55 on"; the test command excludes slow tests.

### Inclusion–exclusion at two scales: 15, 16 and 17 colours for two distances (10–11 October, night)

- **15 colours (Proposition 19).** The 23-point inclusion–exclusion program of Ambrus, Csiszárik, Matolcsi, Varga and
  Zsámboki (`X23`, `m₁(ℝ²) ≤ 0.2470`) at the scale of 1, with only `f(d) = 0` at the scale of `d` (the envelope row of
  Lemma 18: `κ(0) ≤ Σ_{t>0} κ(t) e(Dt)`) and the tangent `κ(0) ≥ 2δ₀δ − δ₀²` to `κ(0) = δ²`. In floating point the
  value is `0.071271 = 1/14.03` at `D = 10⁶`, `0.071104 = 1/14.064` at `10⁸`, about `0.24697 · μ/(1 + μ)`: it stops at
  15 colours. Certified: `m_{1,d}(ℝ²) ≤ 0.0713614 < 1/14` for every `d ≥ 5·10⁵` (`ie_k15.json`).
- **The hit set (Lemma 20 and Proposition 21).** For `B_g = ⋃_i (A − g x_i)` (the points near which `A` meets the copy `gX23`),
  `q = P(S ≠ ∅)` is its density; conditioning the program on `S ≠ ∅` gives `δ ≲ 0.247 q`, and at the scale of `d`,
  `1_{B_g} ≤ Σ_i 1_A(· + g x_i)`, `f(d) = 0` and `J₀(dt) ≥ −e(Dt)` bound the autocorrelation of `B_g` at `d` by
  `ε ≤ Σ_{t>0} κ(t) e(Dt)(529 − H(t))`, `H(t) = Σ_{i,j} J₀(r_ij t)` (the direction `v` of `d` and the rotation `g` are
  independent, so `e^{2πi⟨ξ, dv + gw⟩}` averages to `J₀(2πd|ξ|)J₀(2π|ξ||w|)`). A second program bounds the density of a set that avoids the
  distance 1 up to `ε`: `q ≤ ψ_T^B + L_B ε`; its certificate must satisfy `Q_B(T) ≥ 0` for **all** `2²³` subsets of
  `X23` (with a penalty per unit pair), checked exactly with integers. The two scales then multiply: the value tends
  to about `0.0610 ≈ 0.24697²` (`1/16.4`): an effective form of the upper bound in Bukh's theorem, with `m₁(ℝ²)`
  replaced by the inclusion–exclusion bound `ψ_T^B`.
- **Thresholds.** Floating-point values of the hit-set program (uniform penalty, `L_B = 29.87`): `1/14.72` at
  `D = 10⁸`, `1/15.21` at `2·10⁸`, `1/15.87` at `10⁹`, `1/16.06` at `2.5·10⁹`, `1/16.23` at `10¹⁰`, `1/16.38` at
  `10¹²`. One penalty per unit pair (cutting planes over the subsets) lowers `L_B` to `17.764`: `1/14.57` at `3·10⁷`,
  `1/15.21` at `7·10⁷`, `1/15.40` at `10⁸`, `1/15.70` at `2·10⁸`, `1/16.05` at `8·10⁸`, `1/16.21` at `3·10⁹`, `1/16.29` at
  `10¹⁰` and `1/16.36` at `10¹¹` (the dots of Figure 1).
  Certified: 16 colours for `d ≥ 7·10⁷` and 17 for `d ≥ 8·10⁸` (`ie_k16.json`, `ie_k17.json`, with `ie_B.json`).
  Before, the explicit thresholds were 14 from `25 700` (version 7) and 18 from `10²⁵` (Theorem C).
- **Checks.** `check_ie.py` (exact arithmetic in `ℚ(√3, √11)`, Arb enclosures of `J₀`) and `check_ie_indep.py`
  (written separately by an agent that did not see our code: its own integer interval arithmetic, power series and
  Hankel expansion for `J₀`, its own transcription of the 23 points, checked against the notebook of Ambrus et al.)
  accept the four certificates and reject corrupted ones. Our congruence list (`congruences.py`: 11 226 classes of
  independent sets, 2 302 relations) replaces the list in Ambrus et al.'s data file and implies all of it.
- **Referee.** The seventh internal referee read Propositions 19 and 21, Lemma 20, `check_ie.py` and the literature,
  with a checker of its own: correct, with minor gaps. Its checker and `check_ie.py` both accept the four final
  certificates (exact bounds `0.07136134675…`, `0.06576841780…`, `0.06233298787…`, which the table rounds up
  correctly); it found nothing in the literature with an explicit threshold for 15–17 colours or a density bound below
  `1/14` for a pair. Its main finding: `check_ie.py` range-checked point indices only
  through the distances between pairs of positions, so a one-point "congruence" `[[1], [24], w]` (there is no point
  24) passed, and a crafted certificate that paid for it with `λ₁` and `τ` was certified for 141 colours. The real
  certificates have no such entry (both checkers range-check every index now, and the attack is a test). Also
  applied: the novelty is stated as thresholds lowered from `10²⁵` for density bounds (which bound `χ_f` too);
  "Bukh's theorem made effective" is qualified; `H(t) = ∫|Σ_j e^{it⟨θ, x_j⟩}|² dσ(θ) ≥ 0` is written out; the remark
  that Proposition 19 stops near `0.2470 μ/(1+μ)` is labelled floating point with a heuristic explanation; the
  limit remark is proved (`ie_B.json`, scaled by `1 + O(D^{-1/2})`, also serves as the A side, so
  `lim sup m_{1,d} ≤ (ψ_T^B)²`); unused hypotheses (`0 < δ₀ < 1`, `ϖ_ij ≥ 0`) are dropped; notation renamed (`ϖ_ij`,
  `E₁`, `R`, `L_B`; the edge index no longer clashes with the envelope `e`). An earlier certificate for 15 colours had its constant rounded down (0.07136135 for
  0.0713613504); the final one is 0.0713613468 and `check_ie.py` now prints bounds rounded up.
- **Two test corruptions that were not corruptions.** In the first run of `tests/test_inclusion_exclusion.py` two
  "corrupted" certificates were accepted, rightly: halving `ψ_T` of `ie_k15.json` leaves a valid certificate (its
  `ψ_T` is about `10⁻⁹`; the bound sits in `τδ₀²`), and reversing the first congruence, a pair, changes nothing.
  They are replaced by corruptions that are invalid by construction (every `λ_i` lowered by `10⁻⁶`; the first
  congruence whose rotation is not congruent).

## m₁(ℝ²) ≤ 0.24415: the inclusion–exclusion program beyond 23 points (11 October)

- **The result.** Every measurable planar set avoiding the distance 1 has upper density at most `0.24415`
  (`m₁(ℝ²) ≤ 0.24415`; before: `0.2470`, Ambrus, Csiszárik, Matolcsi, Varga and Zsámboki, Math. Program. 2024). The
  program is theirs; the configuration `X₂₉` is their `X₂₃` plus six points of `ℚ(√3, √11)`, each at distance 1 from
  four to six points of `X₂₉`. With the transfer theorem (papers/forbidden-distances), `χ_f(ℝ²) ≥ 4.0959` (was
  `4.0485`). Data: `data/forbidden_distances/m1/`; paper: `papers/unit-distance-density/` (draft).
- **The search.** The rule of Ambrus et al. (§7): a candidate is at distance 1 from two points and at distance at
  least 0.1 from all. `X₂₃` has 208 candidates; 61 were evaluated one at a time (the 29 of unit degree at least 3 and
  32 of degree 2), each by the program for `X₂₃` plus that point (floating point, `κ` on `t = 0, 0.1, …, 100`, where
  `X₂₃` gives `0.246948`). The best single point lowers the value to `0.246083` (`8.65·10⁻⁴`); unit degree helps on
  average (mean gains `0.9`, `2.5`, `4.2`, `5.3·10⁻⁴` for degrees 2–5). Adding the best points in turn: `0.245583`
  (25 points), `0.245169` (26), `0.244841` (27), `0.244090` (29): about 81% of the sum of the single gains. Ambrus et
  al. had stopped at 24 points because their last point did not help.
- **Certificates.** `m1cert2.py`: the program in floating point (`κ` on `0, 0.1, …, 100` and `100.25, …, 400`,
  relations between sets of at least three points), the relation multipliers rounded and frozen, then a small program
  in `(ψ₀, ψ_T, λ, u)` alone with `Φ ≥ 1 + 2·10⁻⁵` on a fine grid and `Q ≥ 0` on all independent sets. This beats
  rounding and rescaling the whole dual (`X₂₃`: `0.24698967` instead of `0.24700966`) and is faster. A first version
  with `κ` only up to `t = 100` left a dip `Φ ≈ 0.9965` near `t = 104` for `X₂₉`, which cost `3·10⁻⁴` to repair with
  `w` frozen; the tail grid removes it. Certified: `0.24698967` (`X₂₃`, the bound of Ambrus et al.), `0.24522384` (`X₂₆`),
  `0.24414455` (`X₂₉`). `check_m1.py` and the separately written `check_m1_indep.py` accept all three and reject eight
  kinds of corrupted copies (tests/test_m1_density.py).
- **What did not speed up the program** (its cost grows like the cube of the number of relation rows: 25 points 100 s,
  29 points 1800 s, 31 points estimated at hours): column generation over the independent sets (the relation rows block
  partial sets of columns; the value stalled at `0.085` with growing multipliers); generating relation rows from the
  violated ones (still needs 1 568 of 2 122 relations to reach `0.2474` on `X₂₃`, against `0.24695` with all);
  keeping the multipliers of a smaller configuration and freeing only the relations through new points (`X₂₆ → X₂₉`:
  `0.24516` instead of `0.24409`); PDLP (gap `3·10⁻⁵` after 90 000 iterations on `X₂₃`, where the interior-point
  method takes 34 s); HiGHS simplex (over ten minutes on `X₂₃`); Clarabel (as fast as HiGHS, but over 10 GB at 31
  points). Dropping the relations between pairs (they repeat the pair equations) and the crossover saves about 25%.
  Relations matter at all sizes: on `X₂₃`, triangles alone give `0.25028`, sizes 3–4 `0.24754`, 3–5 `0.24697`, all
  `0.24695`.
- **Priority.** Varga announced on the blog of the Rényi Institute's AI group (*Solving a Conjecture of Erdős*,
  10 December 2023) that the group had improved `0.2470` to `0.2415`; the referee found no paper, preprint or
  certificate for it, nor any other improvement of `0.2470` (14 citing works checked, Vallentin's ICM 2026 survey still
  cites `0.2470`). So `0.24415` improves the bound with a published proof, not the announced one, and every text says
  so. (A May 2026 news article that repeats `0.2415` is a garbled secondary report of the blog post.)
- **Referee (AI agent, separately).** Proved "(P) and (A) imply `m₁ ≤ ψ_T`" in full, including the periodic
  reduction and why `t = 0` and the reflections are needed (6 393 of the 10 012 relations of `m1_x29.json` need an
  orientation-reversing isometry); wrote its own checker before reading ours, which accepts all certificates; ran 28
  corrupted certificates and two sharpness tests (`min Φ = 1 ∓ 10⁻⁸`) through the three checkers: every invalid one
  rejected. Findings applied: `check_m1.py` used `assert` for every check, so under `python3 -O` it certified invalid
  certificates (demonstrated: `min Q = −1/3`); it now uses explicit checks, is self-contained, cross-checks the number
  of independent sets, falls back to Python integers instead of rejecting large denominators and reports proven
  violations of `Φ ≥ 1`; `m1cert2.py` no longer overflows when it rescales and checks `Φ` up to `t = 10 000`; the paper
  cites the facts about `J₀` (Nicholson's formula for `|J₀(x)| ≤ √(2/(πx))`).

## m₁(ℝ²) ≤ 0.24380: a seventh point (11 October)

- **The result.** `X₃₀ = X₂₉ ∪ {x₃₀}` with `x₃₀ = x₆ + 1 = (17 − √33)/12 + i(5√3 + √11)/12`, at distance 1 from `x₂`,
  `x₆`, `x₁₂` and `x₂₅`: 84 893 independent sets and 15 709 relations. The program (`κ` up to `t = 400`) gives
  `0.24374315` (`X₂₉`: `0.24409208`) after 51 minutes on one core; the certificate has `ψ_T = 0.2437968178`, so
  `m₁(ℝ²) ≤ 0.24380` and `χ_f(ℝ²) ≥ 4.1017`. `check_m1.py` (52 s), `check_m1_indep.py` (38 s) and the referee's own
  checker (26 s) accept it; 9 474 of its 15 709 relations need a reflection; `m1cert2.py --reuse` rebuilds it byte for
  byte from `m1_x30.json.lp.npz`.
- **Which point.** On `X₂₃`, `x₃₀` had the third largest single gain (`7.38·10⁻⁴`) but only three unit neighbours, so
  the first six additions, all of unit degree at least 4 on `X₂₃`, passed it over; on `X₂₉` it has four. Its gain on
  `X₂₉` is `3.49·10⁻⁴`, half its gain on `X₂₃`.
- **What did not help.**
  - A finer grid in the first program (step `0.025` instead of `0.1` up to `t = 100`, on `X₂₃`): the value rises by
    `2.8·10⁻⁵` (the coarse grid misses the dips of `Φ` between grid points, at `t = 3.75, 6.25, 10.25, …` for `X₂₉`,
    up to `3·10⁻⁴` deep) and the certificate improves by only `7·10⁻⁶` (`0.24698285` instead of `0.24698966`), for
    a program 65% slower.
  - The atom of the spectral measure at 0: for a periodic set of density `δ`, `κ({0}) = δ²`, which the program does
    not impose. At the optimum for `X₂₃` it holds anyway (`κ(0) = 0.060991 ≥ δ² = 0.060983`), so imposing it changes
    nothing.
  - Fewer relations on `X₂₉`: triangles alone give `0.24805`, sizes 3–4 `0.24496`, sizes 3–5 `0.24418`, all
    `0.24409`. Even the relations between sets of 6 to 9 points, a fifth of them, are worth `8·10⁻⁵`, a quarter of a
    point, and the restricted programs were not faster (run four at a time, they took 6 to 38 minutes against 16 for
    the full program run alone).
  - Symmetry: neither `X₂₃` nor `X₂₉` has one; the reflection that keeps the most of `X₂₉` adds six points.

## m₁(ℝ²) ≤ 0.24353: an eighth point, and a better candidate (11 October)

- **The result.** `X₃₁ = X₃₀ ∪ {x₃₁}` with `x₃₁ = x₇ − (1 + i√11)/2 = (9 − √33)/12 + i(5√3 − 3√11)/12`, at distance 1
  from `x₃`, `x₁₇`, `x₂₁` and `x₂₄`: 118 421 independent sets and 23 863 relations. The program gives `0.24347415`
  after 7 133 s (two hours) on one core; the certificate has `ψ_T = 0.2435246150`, so `m₁(ℝ²) ≤ 0.24353` and
  `χ_f(ℝ²) ≥ 4.1063`. `check_m1.py` (59 s), `check_m1_indep.py` (53 s) and the referee's own checker (42 s) accept
  it; 15 125 of its 23 863 relations need a reflection.
- **Other candidates on `X₂₉`** (the program for `X₂₉` plus one point, `0.24409208` without it): `x₃₀` gains
  `3.49·10⁻⁴`; `(−0.2287, 1.5508)` (unit degree 4) `2.53·10⁻⁴`; `(−0.5620, 0.1320)` (degree 5) `2.35·10⁻⁴`; and
  `c* = (15 − √33)/12 − i(√3 + 3√11)/12 ≈ 0.7713 − 0.9735i`, of unit degree 2, **`5.80·10⁻⁴`**, the most of any point
  tried on `X₂₉`. On `X₂₃` its single gain was `7.13·10⁻⁴`, so it keeps most of it while `x₃₀` keeps half: points of
  low unit degree, passed over for the first six additions, are worth more than their degree suggests. `X₃₁ ∪ {c*}`
  (174 474 independent sets, 32 737 relations) is being certified.
- **Several configurations in one program** (each with its own pattern distribution, sharing the measure `κ` and
  the congruences across blocks): `X₂₃` together with a triangular-lattice hexagon of 19 points, a 4 × 4 square grid
  or the Moser spindle gives exactly the value of `X₂₃` alone (`0.24694784`); the extra blocks constrain nothing.
- **Practical.** The container restarted at 04:37 UTC, killing the first run for 32 points after 40 minutes; it was
  restarted. A run of the first program for 31 points needs about 2.5 GB.

## m₁(ℝ³) ≤ 0.15158538: the inclusion–exclusion program in three dimensions (11 October)

- **Literature.** A search (arXiv and the published versions) found the bounds `3/16` (Székely–Wormald 1989),
  `0.165609` (Oliveira Filho–Vallentin 2010; DeCorte et al. cite it as `0.1645090`) and `0.1532996` (DeCorte, Oliveira
  Filho and Vallentin, Math. Program. 2022, Table 2: theta-type program with Boolean-quadric constraints found by
  separation). The program of Ambrus et al. had been used only in the plane; nothing later improves `ℝ³`.
- **The program in `ℝ³`.** Same as in the plane with `Ω(x) = sin x / x` in place of `J₀`, averaging over `O(3)`
  (reflections included), congruence tested by distance-preserving bijections. Without the atom at the origin the
  program for one point is trivial (value 1); with `κ({0}) = δ²` (tangent cuts `κ(0) ≥ 2aδ − a²` in floating point) it
  gives `0.178467`, Oliveira Filho–Vallentin's basic bound for `n = 3`. The dual certificate is then `Φ ≥ m` for
  `t > 0` with `m < 0` allowed, `c = Φ(0) − m > 0`, and `mδ + cδ² ≤ ψ_T`; in practice `ψ_T ≈ 0` and the bound is
  `≈ −m`. A first polishing step that kept the plane's normalization (`Φ ≥ 1`) lost the atom and gave `0.1662` for 19
  points; and a tail margin of `0.03` (fine for `Φ ≥ 1`, but 20 % of `|m|`) cost `1.4·10⁻⁴`; both fixed.
- **Configuration.** The face-centred cubic lattice alone helps little (19 lattice points: `0.176805`). Greedy growth
  from the cuboctahedron and its centre, adding at each step the best of 40–48 points at distance 1 from three points
  already present: `0.1605` at 16 points, `0.1528` at 22 (below `0.1533`), `0.151456` at 27. The first run picked an
  irrational point at 20; from 19 on we kept only points of `ℚ³/√2` (all chosen points before were in it). Gains per
  point fall from `10⁻³` to `10⁻⁴` while the independent sets grow by `1.6×` per point; the 27th point improved the
  certified bound by only `1.7·10⁻⁵`, so we stopped. `1/7` (which would give `χ_m(ℝ³) ≥ 8`) is out of reach this way.
- **Certificates.** 23 points `0.15218069`, 26 points `0.15160217`, 27 points **`0.15158538`** (1 078 relations, 442 of
  them orientation-reversing between non-coplanar sets). `check_m1r3.py` (13 s) and `check_m1r3_indep.py` (1 s,
  written by a separate agent without reading the first) accept them; the second rejects all 19 corruption types it
  was given (and the test suite runs nine more through both). A lowered `ψ₀` is *not* a corruption here: `Φ` only drops
  where `Ω > 0`, where it has room, and the certificate stays valid.
- **Referee.** No error in the argument (periodic reduction from Oliveira Filho–Vallentin §2, Fourier expansion,
  `κ(0) = δ²` exactly, `O(3)` averaging, the quadratic bound); asked for the continuity in `g` of the averaged atom
  densities, and the attribution of the earlier bounds; audited the checker (exact sign of each coefficient now taken
  from the rational, not its ball).

## An independent check of the 187-point witness (28 November)

- **What.** `scripts/independent_check_orbit_witness.py` rechecks `data/W_moser_orbit_9_33.json` without any code from
  `hn/`: elements of `ℚ(√3, √11)` are 4-tuples of rationals with an explicit multiplication table, and all 17 391 pairs
  are decided exactly, with no floating-point prefilter.
- **Result.** 187 distinct points; 508 edges at distance 1, 243 at `d² = (9 − √33)/6` and 252 at `(9 + √33)/6`, as in
  the September run. The formula, written to the encoding stated in
  `certificates/W_moser_orbit_9_33_drat_trim_verification.txt`, is byte-identical to the recorded one (sha256
  `1c4572e3…`), so the two geometric pipelines agree exactly. CaDiCaL 3.1.0 (the September run used kissat) refutes it
  in 2.4 s and drat-trim verifies the proof (53 419 of 93 434 lemmas in the core). Unit edges alone: satisfiable, and
  the colouring returned is checked to be proper (it makes 142 orbit pairs monochromatic).
- **Credit.** Contributed by Parham Ardehaly. Log:
  `certificates/W_moser_orbit_9_33_independent_check.txt`; test: `tests/test_independent_check_orbit_witness.py`.

