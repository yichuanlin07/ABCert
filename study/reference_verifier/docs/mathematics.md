# What the certificate proves

A reported pair of endpoints encloses the supremum of a relative error over compatible original coordinates.
It is not an interval for every observed error.
Order the moments from smallest to largest. Compare only the assessed positive moments.
The corresponding rotational constants have the reverse order.

For a file moment β and an original moment γ, the error relative to the original rotational constant is |γ/β − 1|.
The verification path uses Python integers and rational numbers.
It does not accept floating eigenvalues as evidence.

## Coordinate scale

Write Y for the recorded coordinates in units of the half-step h.
Let w contain the integer mass numerators for a common positive denominator.
Let W equal their sum and Pᵢ = WYᵢ − Σₖ wₖYₖ.
The scaled inertia tensor is

    B = Σᵢ wᵢ [(Yᵢ·Pᵢ)I − YᵢPᵢᵀ].

The common scale cancels in the ratio of moments.
The center shift contributes zero in the linear term because Σᵢ wᵢPᵢ = 0.
For coordinate displacements up to r half-steps, the quadratic term lies between 0 and 3W²r²I.
This follows by removal of the weighted mean from the sum of squares.

Direct rounding uses r = 1. For truncation the file-centered enclosure uses r = 2.
The program also forms a second enclosure about each truncation cell center.
In half-step units the center is Cᵢₖ = Yᵢₖ + sign(Yᵢₖ).
The width from the center to the endpoint is aᵢₖ = 1 for a nonzero file field.
At zero the possible originals range from −2 to 2 with both endpoints excluded.
Consequently the center is zero and aᵢₖ = 2 at zero.
A radius of one at zero would omit feasible originals.

Write the original coordinates as C + e with |eᵢₖ| ≤ aᵢₖ.
The constant term equals B(Y) + [B(C) − B(Y)] = B(C).
The integer calculation includes this displacement exactly and retains B(Y) in the denominator.
For the linear term, evaluate the derivative at C and multiply the absolute value
of each coefficient by the corresponding aᵢₖ before summation.
Removing the mean reduces the sum of squared displacements. Thus each unit vector
has a quadratic contribution in [0, W Σᵢ wᵢ Σₖ aᵢₖ²].
Use the same projected matrix tests with these three terms.
The file-based singular-value shortcut does not apply to the displaced center.
Take the smaller of the two proven upper limits for each axis.
The trials stay strictly within the allowed outer endpoints of the truncation cell.

For a finite conversion from a to binary32, the rounding error is at most 2⁻²⁴|a| + 2⁻¹⁵⁰ in angstroms.
The following decimal step contributes at most h.
The triangle inequality gives

    |a − y| ≤ (h + 2⁻²⁴|y| + 2⁻¹⁵⁰) / (1 − 2⁻²⁴).

For d ≤ 10 the quantity 2⁻¹²⁶/h is smaller than one.
The program uses r = (2²⁴ + max|Y| + 1)/(2²⁴ − 1) before centering.
A point in this outer box alone does not establish a feasible trial.

## Exact root counts

B is real symmetric, so every root of det(tI + B − sI) is real.
The positive roots correspond to moments strictly below s.
Remove all factors of t and ignore zero coefficients when counting sign changes.

Descartes' rule gives upper bounds for the positive and negative root counts from the variations at t and −t.
A gap k between successive nonzero coefficients contributes one variation in total for odd k.
It contributes zero or two for even k.
In both cases the contribution is at most k.
The sum over gaps cannot exceed the degree after removal of the zero roots.

Every remaining root is real and nonzero.
The two root counts sum to that degree with multiplicity.
Both upper bounds must therefore be equalities.
Counting strict inequalities treats a root at s correctly.
The verifier scales B by 2⁶⁴ before integer bisection for the three brackets.

## Separation of the two transverse moments

For a file that fails the three-axis screen, let [aⱼ,bⱼ) bracket the jth increasing eigenvalue of 2⁶⁴B.
Define q = 2⁶⁴·3W²r² using the largest applicable radius about the file.
The square roots of these eigenvalues are the singular values of a matrix of stacked cross-product operators.
Its block for atom i maps u to 2³²√(Wwᵢ) times the cross product of the centered position and u.
For each unit vector u the squared change in this matrix applied to u is at most q.
The estimate follows by removing the weighted mean of the displacements and bounding each squared length by 3r².
Thus each ordered singular value can change by at most √q.

The strict inequality √a₂ − √b₁ > 2√q keeps the second moment above the first for every allowed geometry.
The inertia tensor is positive semidefinite, so this also proves positivity of the second and third moments.
The exact check uses g = a₂ − b₁ − 4q, g > 0 and g² > 16qb₁.
Both squarings compare nonnegative quantities.

Use the same ordered moment bounds and feasible trials below for j = 2, 3.
Neither the min–max principle nor counting with multiplicity requires distinct second and third moments.
For a diatomic file with a one-angstrom bond along x, both moments equal the reduced mass times the squared separation.
If the decimal step s is less than one angstrom, the largest squared separation in a direct cell is (1 + s)² + 2s² in square angstroms.
It exceeds the file value by 2s + 3s² in these units.
The smallest squared separation is (1 − s)².
Tests use the larger deviation to check both endpoints of each interval.

## Independent sufficient tests on the two sides

Let [a,b) enclose β after removal of the bisection scale.
A bound derived from the singular values of the stacked cross-product matrices uses v = 3W²r²/a.
Its upper and lower relative deviations are at most 2√v + v and 1 − max(0,1 − √v)², respectively.
For the upper side, τ ≥ v and (τ − v)² ≥ 4v suffice.
For the lower side, v ≤ 1 and (τ + v)² ≥ 4v suffice.
The lower side always passes for τ ≥ 1.

NumPy suggests three numerical principal axes.
The program scales each vector by 10¹² and rounds the entries to integers.
The three trial directions are rows in the record and columns of U here.
The verifier checks the rank through positive definiteness of G = UᵀU.
Write D = UᵀBU.

The absolute linear coefficient in the trial basis is bounded by rL with

    Lⱼₖ = Σᵢ wᵢ Σₐ |2PᵢₐGⱼₖ − (Pᵢ·uⱼ)uₐₖ − (Pᵢ·uₖ)uₐⱼ|.

For the jth smallest moment, define

    H⁺ = ((1 + τ)a − 3W²r²)G − D
    H⁻ = D − (1 − τ)bG.

For C(H), retain each diagonal entry and replace each other entry by its negative absolute value.
Then zᵀHz ≥ |z|ᵀC(H)|z|.
The verifier tests C(H⁺) − rL on the first j columns and C(H⁻) − rL on the last 4 − j columns.
Positive leading principal minors suffice for each required submatrix.
The min–max principle gives the two ordered moment bounds.

The verifier can combine a singular-value inequality on one side with the projected comparison on the other.
It bisects a grid of 10⁻¹² relative units to find a sufficient upper endpoint.
It also tests the user's exact tolerance without display rounding.

## Feasible trials and output

Each axis supplies the component signs of a diagonal derivative and their negatives.
Direct trials use displacements of 0 or ±0.99999 half-steps.
Truncation trials use 0 or a displacement of 1.99998 half-steps with an admissible sign.
The candidate binary32 coordinates are finite representable numbers in the correct decimal cell.
Conversion to binary32 preserves each of those numbers exactly.
The final decimal rounding permits either nearest value at a tie.

For trial X/s, let [c,d) bracket the moment of X in the same units as [a,b).
The maximum of 0, c/(bs²) − 1 and 1 − d/(as²) is a lower bound on the trial error.
Any strict excess above the specified tolerance proves a counterexample.
The lower endpoint is the largest trial lower bound rounded down.
The search can miss a larger value.
The upper endpoint always comes from a sufficient condition.

The certificate stores each best point as an integer numerator array and a shared denominator in units of h.
Each JSON endpoint uses 10⁻¹² relative units.
The command line converts these integer counts into decimal strings with six places in ppm.
The two endpoints and the decision can use different last digits near the tolerance because the decision uses exact comparisons.
