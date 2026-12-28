# Energies from moments

This note derives the recurrence behind `ε_l`, `energy_coeffs`, `find_epoly` and `energy_polynomials`, and proves that it runs in exact integer arithmetic for rational potentials.
The implementation is `_energy_plan`, `_scaled_energies` and, for polynomials in $\nu$, `_direct_epolys` in [`src/BenderWu.jl`](../src/BenderWu.jl).

## 1. Recurrence

Write $v_n$ for `vcoeffs[n+1]`, the coefficient of $x^{n+2}$ in $V$.
The Hamiltonian is

$$
H(g) = -\tfrac12 \partial_x^2 + \tfrac12 \omega^2 x^2 + \sum_{n \ge 1} g^n v_n x^{n+2}. \tag{1}
$$

For an eigenstate of $H = -\tfrac12\partial_x^2 + W(x)$ with energy $E$, the hypervirial theorem for the operator $x^m \partial_x$ reads

$$
2mE\,\langle x^{m-1} \rangle + \tfrac14 m(m-1)(m-2) \langle x^{m-3} \rangle = 2m \langle x^{m-1} W \rangle + \langle x^m W' \rangle. \tag{2}
$$

Expand $\langle x^p \rangle = \sum_l g^l \langle x^p \rangle_l$ and $E = \sum_l g^l \varepsilon_l$.
The order $g^l$ of Eq. (2) is

$$
\omega^2 (m+1) \langle x^{m+1} \rangle_l = 2m \sum_{j=0}^{l} \varepsilon_j \langle x^{m-1} \rangle_{l-j} + \tfrac14 m(m-1)(m-2) \langle x^{m-3} \rangle_l - \sum_n (2m+n+2)\, v_n \langle x^{m+n+1} \rangle_{l-n}, \tag{3}
$$

with $\langle x^0 \rangle_l = \delta_{l0}$.
Here and below, sums over $n$ run over $1 \le n \le l$, and terms whose prefactor vanishes are dropped, so no moment with a negative power appears.
The Hellmann-Feynman theorem, $dE/dg = \langle \partial_g H \rangle$, closes the system:

$$
l\, \varepsilon_l = \sum_n n\, v_n \langle x^{n+2} \rangle_{l-n}. \tag{4}
$$

The level enters only through $\varepsilon_0 = \omega(\nu + \tfrac12)$.
This scheme for anharmonic oscillators is described in R. J. Swenson and S. H. Danforth, [J. Chem. Phys. 57, 1734 (1972)](https://doi.org/10.1063/1.1678462).

For $\varepsilon_l$ with $l \le N$, it is enough to know $\langle x^p \rangle_l$ for $p + l \le N + 2$.
Eq. (4) needs $p + l' = l + 2$, and every moment on the right of Eq. (3) has the same or a smaller $p + l$ than the one on the left.
Moments with odd $p + l$ vanish by parity.
That leaves about $N^2/4$ cells.
Each needs at most $N/2$ products for the sum over $j$ and one per coupling for the sum over $n$, so a solve takes $O(N^3)$ operations.

## 2. Scaling

Substitute

$$
\langle x^p \rangle_l = s^p \lambda^{-l} M_{p,l}, \qquad \varepsilon_l = 2\omega^2 s^2 \lambda^{-l} e_l, \qquad w_n = \frac{v_n (\lambda s)^n}{2\omega^2}, \qquad q = \frac{1}{4 \omega^2 s^4}. \tag{5}
$$

Eqs. (3) and (4) become

$$
(m+1) M_{m+1,l} = 4m \sum_j e_j M_{m-1,l-j} + q\, m(m-1)(m-2) M_{m-3,l} - 2 \sum_n (2m+n+2)\, w_n M_{m+n+1,l-n}, \tag{6}
$$

$$
l\, e_l = \sum_n n\, w_n M_{n+2,l-n}, \qquad e_0 = \frac{\nu + \tfrac12}{2 \omega s^2}. \tag{7}
$$

One kernel solves Eqs. (6) and (7) for every number type.
Only the scales $s$ and $\lambda$ differ.

## 3. Rational potentials

Let $t = 2\omega = a/b$ in lowest terms and $D$ the least common denominator of the $v_n$.
Choose $s^2 = 1/t$ and $\lambda = C t^{3/2}$ with $C = D$ if $t = 2$ and $C = Dab$ otherwise.
Then $q = 1$, $4e_0 = 2(2\nu+1)$ and

$$
w_n = 2 v_n C^n t^{n-2}, \qquad e_l = \frac{(C^2 t^3)^{l/2}}{\omega}\, \varepsilon_l = 2\, C^l t^{(3l-2)/2} \varepsilon_l. \tag{8}
$$

**Claim.** The $w_n$, all $M_{p,l}$, and $e_l$ for $l \ge 1$ are integers.

*Couplings.* For $t = 2$, $w_n = 2^{n-1} D^n v_n$. Otherwise $w_n = 2 (D^n v_n)\, a^{2n-2} b^2$. Both are integers for $n \ge 1$.

*Energies.* Write the eigenfunction as $e^{-\omega x^2/2} P(x)$ with $P = \sum_l g^l P_l$, where every $P_l$ is a polynomial in $x$ and $P_0$ has degree $\nu$.
Let $r = P'/P$, expanded in $g$ and then at large $x$.
The Schrödinger equation becomes the Riccati equation

$$
r' + r^2 - t x r = 2 \sum_n g^n v_n x^{n+2} - t\nu - 2 \sum_{l \ge 1} \varepsilon_l g^l. \tag{9}
$$

Order by order, $r = \sum_l g^l r_l$ with $r_l = \sum_{j \ge 0} c_{l,j}\, x^{l+1-2j}$, for two reasons.

- *Parity.* The symmetry $g \to -g$, $x \to -x$ of $H(g)$ gives $r_l(-x) = (-1)^{l+1} r_l(x)$, so the powers decrease in steps of two.
- *Leading power.* For $l = 0$, $r_0 = P_0'/P_0 = \nu/x + O(x^{-3})$. Let $l \ge 1$ and assume the claim for all lower orders. If $r_l$ started at $x^d$ with $d > l+1$, then $-t x r_l$ would contribute a term $x^{d+1}$ at order $g^l$ of Eq. (9). Nothing can cancel it: $r_l'$ and $2 r_0 r_l$ start at $x^{d-1}$ or lower, and the products of lower orders and the right-hand side at $x^{l+2}$ or lower.

For $l \ge 1$, $r_l$ has no $x^{-1}$ term.
To see this, expand

$$
r = \partial_x \log P = \frac{P_0'}{P_0} + \partial_x \log\Bigl(1 + \sum_{l \ge 1} g^l \frac{P_l}{P_0}\Bigr). \tag{10}
$$

The coefficient of $g^l$ in the last logarithm is a polynomial in the ratios $P_j/P_0$ with $j \le l$.
Each ratio is a Laurent series in $1/x$, so $r_l$ is the derivative of a Laurent series, and such a derivative has no $x^{-1}$ term.

In terms of $\tilde c_{l,j} = C^l t^{l-1+j} c_{l,j}$, with $\tilde c_{l,-1} = 0$, the coefficients of Eq. (9) read

$$
\tilde c_{l,j} = (l+3-2j)\, \tilde c_{l,j-1} + \sum_{l'+l''=l}\ \sum_{j'+j''=j} \tilde c_{l',j'}\, \tilde c_{l'',j''} - w_l\, \delta_{j,0}. \tag{11}
$$

The two cells $\tilde c_{0,0} = 0$ and $\tilde c_{0,1} = \nu$ are the starting values, and Eq. (11) gives all others.
Because $\tilde c_{0,0} = 0$, its right-hand side does not contain $\tilde c_{l,j}$ itself.
The exception is the $x^{-1}$ term, $j = (l+2)/2$ for even $l \ge 2$.
There $\tilde c_{l,j} = 0$, and Eq. (9) has the additional term $-2\varepsilon_l$, so minus the right-hand side of Eq. (11) equals $2 C^l t^{(3l-2)/2} \varepsilon_l = e_l$.
Eq. (11) contains no division, so by induction every $\tilde c_{l,j}$ and every $e_l$ with $l \ge 1$ is a polynomial in $\nu$ and the $w_n$ with integer coefficients.

*Moments.* Treat all $w_n$ as independent variables, including those that are zero in the given potential.
The Hellmann-Feynman theorem for the coupling $v_n$ gives $\langle x^{n+2} \rangle_l = \partial \varepsilon_{l+n} / \partial v_n$.
With $C$ and $t$ held fixed, this reads in scaled variables

$$
M_{n+2,l} = \frac{\partial e_{l+n}}{\partial w_n}, \qquad n \ge 1. \tag{12}
$$

The derivative of a polynomial with integer coefficients has integer coefficients, so $M_{p,l}$ is an integer for $p \ge 3$.
For $p = 1$, Eq. (6) with $m = 0$ contains no division.
For $p = 2$, Eq. (6) with $m = 1$ has an even right-hand side, because $4e_0 = 2(2\nu+1)$. $\square$

So the divisions by $m+1$ and $l$ in Eqs. (6) and (7) leave no remainder, and the solver needs no fractions and no gcds until it converts $e_l$ back to $\varepsilon_l$.
The code checks every remainder anyway and throws if one is nonzero.

## 4. Floating-point potentials

The moments grow much faster than the energies: in the unperturbed state, $\langle x^p \rangle$ is of order $((p+\nu)/\omega)^{p/2}$.
Left unscaled, they overflow in cases where $\varepsilon_l$ is a moderate number.
The solver takes $s^2$ close to $(N + 2 + 2\nu)/(2\omega)$, which compensates this growth, and $\lambda s$ as large as a simple bound for $|w_n| \le 1$ allows.
Both $s^2$ and $\lambda s$ are powers of two, so the scaling itself adds no rounding error as long as the scaled numbers stay in the normal range.
`Float32` and `Float16` have too little range for this and are computed in `Float64`.

One coupling, the strongest in this sense, determines $\lambda s$.
An energy that only involves much weaker ones can underflow in scaled form.
In `Float64` this takes couplings many tens of orders of magnitude apart, or very different powers of $x$ with large couplings.
The solver then repeats the calculation in `BigFloat`, takes the affected energies from there, rounds them back and prints a warning.
It also does so for an energy that is zero or below the square root of the smallest normal number in scaled form, if the couplings that can enter it could have caused an underflow on the way.
In scans with one very weak coupling, this caught every loss of digits up to order 300 for energies and order 200 for the coefficients of section 5.
At higher orders, the check can miss some.
`BigFloat` potentials throw an `ArgumentError` instead, but their range is so large that this hardly occurs.

Energies taken from the Bender-Wu recurrence lose all digits at high levels, because $\varepsilon_l$ is a small difference of large wave-function coefficients.
The moment recurrence avoids this particular cancellation.
For $V = x^2/2 + x^3 + x^4$ in `Float64`, the worst relative error over orders up to 20 is:

| $\nu$ | Bender-Wu | moments |
|---:|---:|---:|
| 0 | 8e-16 | 4e-17 |
| 10 | 2e-5 | 4e-16 |
| 30 | 3e9 | 5e-16 |
| 1000 | 1e84 | 6e-16 |

Other cancellations remain.
For $V = x^2/2 + x^3 + \tfrac52 x^4$, the cubic and the quartic term each contribute an amount of order $\nu^2$ to $\varepsilon_2$, but the sum is $\tfrac12$ at every level.
`Float64` returns this correctly at $\nu = 1000$ and gives 0 at $\nu = 2^{30}$.
Energies also overflow once they exceed the range of the number type.
For $V = x^2/2 + x^4$ in `Float64`, that happens at order 282 for $\nu = 0$, 200 for $\nu = 100$ and 152 for $\nu = 1000$.
At high levels and high orders, a scaled energy can overflow before the energy itself does, and the result is then `Inf` or `NaN`.
Rational potentials have neither problem.

## 5. Energies as polynomials in ν

The scale $s$ in Eq. (5) may depend on the level.
Take $s^2 = K s_0^2$ with $K = 2\nu + 1$ and keep $\lambda s = \lambda_0 s_0$ fixed.
Then $w_n$ does not depend on $\nu$, and

$$
e_0 = \frac{1}{4 \omega s_0^2}, \qquad q = \frac{u}{4 \omega^2 s_0^4}, \qquad u = \frac{1}{K^2}, \qquad \varepsilon_l = 2 \omega^2 s_0^2 \lambda_0^{-l}\, K^{l/2+1} e_l(u). \tag{13}
$$

The level enters Eqs. (6) and (7) only through $q$, so $M_{p,l}$ and $e_l$ are polynomials in $u$.
By induction, their degrees are at most $\lfloor (p+l)/4 \rfloor$ and $\lfloor (l+2)/4 \rfloor$:
in every product on the right of Eq. (6), these bounds add up to at most $\lfloor (m+1+l)/4 \rfloor$.
Hence, for even $l$, $\varepsilon_l$ contains only the powers $K^{l/2+1}, K^{l/2-1}, \dots$
It is a polynomial in $\nu$ of degree at most $l/2+1$ and has parity $(-1)^{l/2+1}$ in $\nu + \tfrac12$.

For floating-point potentials, `find_epoly` and `energy_polynomials` run the same kernel once on polynomials in $u$.
The alternative is to interpolate $\varepsilon_l$ in $\nu(\nu+1)$ from integer levels, but this amplifies the rounding errors of the samples, however accurately the interpolation itself is done.
The worst relative error of a coefficient in `Float64` is:

| $V$ | order | interpolation | one solve |
|---|---:|---:|---:|
| $x^2/2 + x^4$ | 20 | 2e-14 | 1e-16 |
| | 50 | 3e-6 | 3e-16 |
| $x^2/2 + x^3 + x^4$ | 20 | 3e-13 | 2e-15 |
| | 50 | 4e-3 | 9e-15 |
| $x^2(1-x)^2/2$ | 20 | 3e-13 | 2e-16 |
| | 50 | 3 | 2e-15 |

If one coefficient of an order may have lost digits to underflow, the solver takes the whole polynomial of that order from `BigFloat`.
The coefficients span a wider range than an energy at a single level, so they can overflow although all of them are representable.
For $V = x^2/2 + x^4/128$ in `Float64`, they are correct at order 480, but `NaN` at order 510, where the ground-state energy is still finite.

Rational potentials keep the interpolation, which is exact for them.
Multiplying polynomials makes the single solve $O(N^5)$, compared with $O(N^4)$ for the $O(N)$ samples.
With exact arithmetic, both take about the same time for one polynomial of order 50 (1.4 and 1.6 ms for the quartic), but the single solve is two to four times slower at orders 100 to 150.
