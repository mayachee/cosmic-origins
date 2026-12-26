# Can this closed universe keep bouncing?

A classical solution of the model below has a repeating geometry. Its minimum radius is approximately 0.978586 in units of the bounce timescale, and its maximum is 1.291027. A cycle lasts about 5.012302 time units. One homogeneous perturbation grows by a factor of roughly 7,600 per cycle while linearization applies. The repeat is extremely fragile.

![One cycle in the model](cycle.svg)

## What was assumed

Set the speed of light to one. Use cosmic time in units of T, curvature radius in units of T, fields in reduced Planck units, and potential in units of the reduced Planck mass squared divided by T squared. Write a and H for the dimensionless scale factor and expansion rate. Take Einstein gravity, closed FLRW spatial slices of unit positive curvature before rescaling, and two canonical, minimally coupled scalars. The massless field $\chi$ has a conserved momentum $p=a^3\dot\chi$. Define the other field and its potential parametrically by

$$
\frac{d\phi}{d\theta}=F=\sqrt{4-2\cos^4\theta},\qquad
V(\phi(\theta))=1+\frac43\cos^2\theta,\qquad \phi(0)=0.
$$

**A modeling choice matters here.** The single bounce $a=\cosh(t/\sqrt3)$ only fixes the potential on the branch $\sin\theta=\tanh(t/\sqrt3)$ with $|\theta|<\pi/2$. I continued the same smooth formula to all real $\theta$. It defines a periodic potential as a function of the canonical field because F is positive and periodic. A different continuation can change the answer. The cycle traverses successive periods of the potential. The absolute scalar values drift while their velocities, stress tensor and geometry repeat.

## Finding a cycle without simulating infinitely many bounces

Start at $\theta=0$, $H=0$, $\dot\chi=\sqrt{2/3}$ and $\dot\phi=r\sqrt{2/3}$. The Friedmann constraint fixes $a_0=3/\sqrt{8+r^2}$. The initial acceleration is positive for $r^2<5/2$. On the increasing-field branch eliminate the field velocity using

$$
v^2=6(H^2+a^{-2})-2V-p^2a^{-6},\qquad v=\dot\phi>0.
$$

Take $x=\tan(\theta/2)$ from 0 to 1. Then $c=\cos\theta=(1-x^2)/(1+x^2)$ and $G=2F/[(1+x^2)v]$. The equations to integrate are

$$
\frac{d}{dx}(a,H,t)=G(aH,Y,1),\qquad Y=V-3H^2-2/a^2.
$$

These follow from the Friedmann constraint and $\dot H=1/a^2-(v^2+p^2/a^6)/2$. The scalar equation follows by differentiation and conservation of p since v stays positive.

The interval check gives the following signs for $H$ at $\theta=\pi/2$.

| Initial velocity ratio r | Final H, rounded | Behavior at that field value |
| --- | ---: | --- |
| 1.1824534025 | +2.21e-10 | Still expanding |
| 1.1824534026 | -5.03e-10 | Already contracting |

The whole bracket stays regular. Continuous dependence gives at least one zero between those inputs. At the zero, $a^2<2$ and $V=1$, so $\dot H=1-2/a^2<0$. This is a maximum. Reflect the trajectory around this point by sending $\theta$ to $\pi-\theta$ and H to its negative. Time reversal and the symmetry of V and F give the contracting half by uniqueness. At $\theta=\pi$ the same $a,H,v,\dot\chi$ recur. Repeating the reflection produces an orbit for all real cosmic times. The positive lower bound on a also makes the null affine length and timelike proper time infinite in both directions for the ideal FLRW metric. For a geodesic with conserved spatial momentum magnitude P, the respective length integrands are proportional to a and to $(1+P^2/a^2)^{-1/2}$.

The previously tested $r=1.18$ has a different history. It reaches a second minimum near $t=3.8331$ and then expands past $a=\sqrt3$. Since $V\ge1$, $H^2\ge 1/3-1/a^2$ prevents any later turnaround. By symmetry there is a matching minimum at negative time. That example has three minima in its full history.

## Stability test

Fix p at the periodic orbit and linearize the map from $\theta=0$ to $\pi/2$ in the variables $(a,H)$. Call its derivative M with rows $(A,B)$ and $(C,D)$. The two off-diagonal entries of the differential equation's Jacobian are

$$
G a(1-6H^2/v^2),\qquad
G\left[4/a^3+Y(6/a^3-3p^2/a^7)/v^2\right].
$$

Both are strictly positive throughout the verified half orbit. Thus each coordinate basis vector flows into the positive quadrant, giving $B,C>0$. The determinant of M stays positive by the linear flow determinant formula. With $R=\mathrm{diag}(1,-1)$ the full derivative is $RM^{-1}RM$ by reflection. Its determinant is one and its trace is

$$
2+4BC/\det M>2.
$$

One multiplier therefore exceeds one. This establishes homogeneous linear instability even without trusting the decimal estimate of its size. No claim is made about the stability of other periodic solutions, inhomogeneous spectra, entropy, or quantum corrections.

## Reproduction

Run these two commands with Python 3.9 or later. Only the standard library is used.

~~~sh
python cycle_check.py
python cycle_multiplier.py
~~~

[cycle_check.py](cycle_check.py) checks existence and the strict sign inequalities with fixed-point interval arithmetic. All endpoints use integer multiples of $10^{-36}$ rounded outward. Only display uses floating point. On each of 256 subintervals, the code bounds the vector field on a trial box. The displacement enclosure lies strictly inside that box, so no solution can exit during the step. Normalized Taylor coefficients through degree 11 are computed at the left endpoint, with the order 12 remainder coefficient bounded over the entire box. The verification runs for both endpoints and the full initial bracket. The interval result for twice the travel time is inside [5.01230239, 5.01230242]. The check depends on the equations and code being correct and has not been independently audited.

[cycle_multiplier.py](cycle_multiplier.py) separately uses fourth-order Runge-Kutta in the angle and centered differences of the full return map. It estimates the growing multiplier near 7599.05. Finite difference errors and nonlinear growth limit precision. Repeating a rounded initial value for many cycles quickly loses accuracy.

## Context

Positive-curvature bounces and unstable repeating trajectories occur in other scalar cosmologies. See [Matsui, Takahashi and Terada](https://arxiv.org/abs/1904.12312) and [regularity in scalar field cosmological dynamics](https://arxiv.org/pdf/0705.4036). The particular calculations above are for this specified model. These results do not establish that our universe followed this history.
