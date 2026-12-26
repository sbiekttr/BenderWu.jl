# Energies from moments

This note derives the recurrence behind `ε_l`, `energy_coeffs` and `find_epoly`, and proves that it runs in exact integer arithmetic for rational potentials.
The implementation is `_energy_plan` and `_scaled_energies` in [`src/BenderWu.jl`](../src/BenderWu.jl).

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
The Hellmann-Feynman theorem, $dE/dg = \langle \partial_g H \rangle$, closes the system:

$$
l\, \varepsilon_l = \sum_n n\, v_n \langle x^{n+2} \rangle_{l-n}. \tag{4}
$$

The level enters only through $\varepsilon_0 = \omega(\nu + \tfrac12)$.
This scheme for anharmonic oscillators is described in R. J. Swenson and S. H. Danforth, [J. Chem. Phys. 57, 1734 (1972)](https://doi.org/10.1063/1.1678462).

For $\varepsilon_l$ with $l \le N$, it is enough to know $\langle x^p \rangle_l$ for $p + l \le N + 2$.
Eq. (4) needs $p + l' = l + 2$, and every moment on the right of Eq. (3) has the same or a smaller $p + l$ than the one on the left.
Moments with odd $p + l$ vanish by parity.
That leaves about $N^2/4$ cells with at most $N/2$ products each, so a solve takes $O(N^3)$ operations.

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

*Energies.* Write the eigenfunction as $e^{-\omega x^2/2} P(x)$ and let $r = P'/P$.
The Schrödinger equation becomes the Riccati equation

$$
r' + r^2 - t x r = 2 \sum_n g^n v_n x^{n+2} - t\nu - 2 \sum_{l \ge 1} \varepsilon_l g^l. \tag{9}
$$

Order by order, $r = \sum_l g^l r_l$ with $r_l = \sum_{j \ge 0} c_{l,j}\, x^{l+1-2j}$.
The powers follow from parity and from the leading behaviour at large $x$.
Moreover $r_0 = P_0'/P_0 = \nu/x + O(x^{-3})$, and $r_l$ for $l \ge 1$ is a derivative of a Laurent series, so it has no $x^{-1}$ term.
In terms of $\tilde c_{l,j} = C^l t^{l-1+j} c_{l,j}$, the coefficients of Eq. (9) read

$$
\tilde c_{l,j} = (l+3-2j)\, \tilde c_{l,j-1} + \sum_{l'+l''=l}\ \sum_{j'+j''=j} \tilde c_{l',j'}\, \tilde c_{l'',j''} - w_l\, \delta_{j,0}, \tag{10}
$$

with $\tilde c_{0,0} = 0$ and $\tilde c_{0,1} = \nu$.
At $j = (l+2)/2$, the $x^{-1}$ term, the left-hand side vanishes instead, and minus the right-hand side equals $2 C^l t^{(3l-2)/2} \varepsilon_l = e_l$.
Eq. (10) contains no division, so by induction every $\tilde c_{l,j}$ and every $e_l$ is a polynomial in $\nu$ and the $w_n$ with integer coefficients.

*Moments.* Treat all $w_n$ as independent variables, including those that are zero in the given potential.
The Hellmann-Feynman theorem for the coupling $v_n$ gives $\langle x^{n+2} \rangle_l = \partial \varepsilon_{l+n} / \partial v_n$, which in scaled variables is

$$
M_{n+2,l} = \frac{\partial e_{l+n}}{\partial w_n}, \qquad n \ge 1. \tag{11}
$$

The derivative of a polynomial with integer coefficients has integer coefficients, so $M_{p,l}$ is an integer for $p \ge 3$.
For $p = 1$, Eq. (6) with $m = 0$ contains no division.
For $p = 2$, Eq. (6) with $m = 1$ has an even right-hand side, because $4e_0 = 2(2\nu+1)$. $\square$

So the divisions by $m+1$ and $l$ in Eqs. (6) and (7) leave no remainder, and the solver needs no fractions and no gcds until it converts $e_l$ back to $\varepsilon_l$.
The code checks every remainder anyway and throws if one is nonzero.

## 4. Floating-point potentials

The moments grow much faster than the energies: in the unperturbed state, $\langle x^p \rangle$ is of order $((p+\nu)/\omega)^{p/2}$.
Left unscaled, they overflow in cases where $\varepsilon_l$ is a moderate number.
The solver takes $s^2$ close to $(N + 2 + 2\nu)/(2\omega)$, which keeps the moments near one, and $\lambda s$ small enough that $|w_n| \le 1$.
Both scales are powers of two, so the scaling itself adds no rounding error.

Energies taken from the Bender-Wu recurrence lose all digits at high levels, although the wave-function coefficients themselves stay accurate: $\varepsilon_l$ is a small difference of large terms.
The moment recurrence does not show this loss.
For $V = x^2/2 + x^3 + x^4$ in `Float64`, the worst relative error over orders up to 20 is:

| $\nu$ | Bender-Wu | moments |
|---:|---:|---:|
| 0 | 8e-16 | 4e-17 |
| 10 | 2e-5 | 4e-16 |
| 30 | 3e9 | 5e-16 |
| 1000 | 1e84 | 6e-16 |
