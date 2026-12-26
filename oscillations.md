# An oscillating scalar and a finite stability test

The [previous solution](cycles.md) had a homogeneous instability. Here the scalar turns at each bounce. With a different potential and a different free-field momentum, the tested linear modes show no exponential growth. Finite changes to the initial data can still end the cycles. These are classical model calculations with no fit to observations.

![Two homogeneous trajectories at fixed free-field momentum](oscillations.svg)

## Constructing the model

Take the same closed FLRW geometry and canonical fields. Use reduced Planck units for fields and the exact minimum radius as the length and time unit, with light speed one. Choose $e=0.15$, $K=0.19$ and $\omega^2=(1-K)/e=5.4$. Here K represents the free-field kinetic energy density at unit radius. Spatial curvature is +1. I chose these parameters after scanning trial models for stable linear modes. This is an existence search with selection by performance.

$$
a=1+e(1-\cos\omega t),\quad z=\cos(\omega t/2),\quad
\dot\chi=\sqrt{2K}/a^3.
$$

Write $b=1+2e(1-z^2)$. Along the reference solution $a=b$. In a disturbed universe b is just a function of the scalar coordinate z. Define

$$
G=\frac2b\sqrt{(1-K)(1+e)+Ke\sum_{j=1}^4b^{-j}},
\qquad \frac{d\phi}{dz}=-2G/\omega,\quad \phi(0\text{ in }z)=0.
$$

$$
V(z)=-3\omega^2+\frac{5\omega^2(1+e)}{b}
+\frac{2-2\omega^2(1+2e)}{b^2}.
$$

The potential is continued with this same formula wherever $b>0$, including the small excursions past $|z|=1$ in perturbed runs. The derivation uses $\dot\phi^2=2/a^2-2\dot H-2K/a^6$ and $V=3H^2+2/a^2+\dot H$. Direct substitution gives $\dot\phi=G\sin(\omega t/2)$. The scalar equation follows by conservation away from the turning points and extends by continuity. The geometry repeats after $P=2\pi/\omega=2.70385245$. The field $\phi$ changes sign after P and repeats after 2P. The free field drifts by a constant shift each period.

## Testing disturbances

Run [oscillations.py](oscillations.py) with Python 3, NumPy and SciPy. Run [plot_oscillations.py](plot_oscillations.py) to redraw the figure. The integrator uses DOP853. The code evolves independent initial displacements and velocities, then computes the eigenvalues of the return matrix. After P it reflects the oscillating field and its derivative to compare with the initial state. Integrating over 2P without reflection reproduced the squared matrices within $3\times10^{-10}$ in the largest absolute entry for the uniform, scalar and tensor tests.

- Uniform perturbations use the minimum-radius section $H=0$, fixing the momentum of the free field and ignoring its constant offset. The linearized Friedmann constraint gives the initial radius shift. The return time correction is $\delta t=-\delta H/\dot H$.
- For spatial harmonics $n\ge2$ write $p=n(n+2)/a^2$, $v=\dot\phi$, $w=\dot\chi$, $U=V_{,\phi}$, $B=V_{,\phi\phi}$ and $L=v^2+w^2$. The scalar field displacements are f and g in Newtonian gauge. The metric constraints and evolution equations used are

$$
\Psi=-\frac{v\dot f+w\dot g+(U+3Hv)f+3Hwg}{2(p-3/a^2-L/2)},
\qquad \dot\Psi=(vf+wg)/2-H\Psi.
$$

$$
\ddot f+3H\dot f+(p+B)f=4v\dot\Psi-2U\Psi,\qquad
\ddot g+3H\dot g+pg=4w\dot\Psi.
$$

- For the exceptional dipole use the relative displacement $D=f-(v/w)g$. Combining the field equations and constraints gives $\ddot D+(3H+2vU/L)\dot D+[3/a^2+B+2U(U+3Hv)/L]D=0$. The relative mode avoids counting a residual coordinate transformation as a growing signal.
- Each transverse traceless polarization satisfies $\ddot h+3H\dot h+ph=0$.

| Test | Numerical result |
| --- | --- |
| Uniform return | Trace -0.73575804, determinant 1 within 2e-12 |
| Dipole relative mode | Trace -1.75823127, determinant 1 within 2e-12 |
| Scalar and tensor harmonics 2 through 64 | Maximum deviation of multiplier magnitudes from one about 9.3e-12 at the tighter tolerance |

The maximum deviation for the spatial scan fell from about 1.8e-9 when the relative integration tolerance decreased from 2e-10 to 2e-12. These are numerical checks, with no interval bounds. Unit multiplier magnitudes allow persistent oscillations. The uniform section at fixed free-field momentum preserves area in canonical coordinates by Hamiltonian evolution. Its two multipliers are reciprocal, which excludes simultaneous damping of both independent perturbations. Bounded motion need not mean return to the original orbit.

## Finite disturbances and escape

Set $z=1$, $H=0$ and change $\dot\phi$ from zero by the listed amount. Solve for the nearby initial radius from the constraint. The integration then uses the full homogeneous equations for a, H, z and $\dot\phi$. Counts are subsequent minima within 100.5 reference periods. The initial minimum is excluded.

| Initial scalar velocity | Subsequent minima | Outcome |
| ---: | ---: | --- |
| -0.001 | 100 | Oscillating at the end |
| 0 | 100 | Reference solution |
| +0.001 | 100 | Minimum radii 0.99302 to 1.00492 |
| +0.002 | 48 | Sustained expansion |
| +0.003 | 11 | Sustained expansion |
| +0.005 | 5 | Sustained expansion |

The escape counts were unchanged at both tested tolerances. These examples do not establish a sharp threshold.

For $|z|\le1$, V increases with $|z|$ from approximately 0.560355 to 2.81. In expansion the scalar energy $E_\phi=\dot\phi^2/2+V$ obeys $\dot E_\phi=-3H\dot\phi^2\le0$. Once inside this well with $E_\phi<V(1)$, the scalar cannot leave during expansion. If also $3/a^2<V(0)$, then $3H^2\ge V(0)-3/a^2>0$. A first subsequent turnaround is impossible. The integration checks all these conditions together. The analytic implication is conditional on reaching this region. The entry times are numerical estimates.

## Scope

The tests leave open higher harmonics and narrow resonances, nonlinear coupling between spatial modes, entropy generation, particle creation, and quantum stability. The model contains no radiation era or mechanism for realistic reheating. Sustained expansion in this potential is not evidence for the observed hot Big Bang.

For related analyses in different models see [Graham et al. on stability of the simple harmonic universe](https://arxiv.org/abs/1405.0282) and [Martin and Peter on perturbations in a closed bounce](https://arxiv.org/abs/hep-th/0307077).
