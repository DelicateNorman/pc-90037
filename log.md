# PC-90037 work log — 16 December 2026 UTC

09:59–10:02. Checked #727, #924, #925 and #968. The latter's
research note has a quartic threshold at a strict endpoint gap
and a lower bound S cos(A delta / S). Its upper construction has
a radial excess of order f^4 in generator speed. Try instead
a path of endpoints on one meridian lifted with EXACT radial cost S:
interpolate the azimuthal rotation generator linearly from J to
Ad(Q0^{-1})J and use a right factor exp(-fJ). Differentiation
with respect to f in the body frame is linear in time. The
transverse and radial derivatives are not exactly orthogonal;
bounding their norms separately would give a false Lipschitz
test.

10:02–10:03. The cross term is O(f^3). A straight hidden line
with bounded azimuth speed would spend O(delta^6) extra in the
derivative, enough for a sextic law. Instead pack length comparable
to 1/delta in a fixed slack patch, and spend one full turn only
on one straight-sided part of the boundary, spread across all
straight runs. This costs O(delta) azimuth speed, hence
O(delta^4) cross term and O(delta^8) derivative excess. Plan
a finite net using strict clearance r0<delta. Reconnect the
terminal texture at small latitude using a real lift on the
outer boundary, including when A=gamma.

10:04–10:10. Wrote up the eighth-order folded tube attempt.
Fixed the ambient degree -1 map and its slack disk first, then
the connecting annulus, the tube thickness factor K, and lastly
the O(delta^8) radial slack coefficient. Bounded the relative
boundary angle in chord distance before extending it. Pauli
matrix central differences at 65 digits over both poles and
four gaps (120 cases) gave speed error 5.43255e-24. Omitting
slack made the Gram test fail; normalized overshoots approached
0.0035259. Offset-boundary test with 1,2,5,10,17 turns gave
relative degree zero for both orientations, and ±2 with the
wrong matching. These tests concern the first approach.

10:11–10:12. Reconsider the near-saturated direction. A transverse
displacement x is beneficial for the measurement at the two ends
of each vertical segment: it gains order x^2 in squared polar
angle. Need to lift that displacement so as to spend at most
order x^2 in vertical speed. Multiply the meridional path on
the right by a constant-speed small correction in the body frame.
Its first-order field is orthogonal to the saturated direction,
including after meridional differentiation. Shrinking meridional
slope by order x^2 should suffice for exact infimum. Finite nets
at equality need a separate solution: two antipodal balls tangent
at the center miss transverse points.

10:13–10:14. Equality would require a finite set of rays
positively spanning the plane at each endpoint obstruction.
An attempt to saturate a radial generator simultaneously on
several rays suggests comparing DIFFERENT radii, not just the
angular derivative. If the image directions contract, use a
strictly positive barycentric combination of the source rays:
either the images are congruent, or the nonzero combination of
images gives a local missing direction for the obstruction, so
that interpolation can be perturbed off the cut. On congruent
rays integrate the forced generator derivative down to time
zero. In the pole frame its normalized difference is
C sin(f) e - S f z cross e - C (1-cos(f)) z.
The mixed term for a second ray contains sin(angle) times
f g (f^2-g^2); try radius ratio satisfying r+1/r=4 for angles
between 60 and 120 degrees. For close rays let the ratio approach
one. This could exclude finite-net equality at large gaps.

10:15–10:17. Replaced the asymptotic construction by the
single-axis one. The constants are chosen in order: first
the mixed derivative bounds of the untapered chart, then
D0 for the determinant test, then a small chart. Use the
regular disk of #968, the orthogonal polar factor, the
logarithmic cutoff rate and a large fixed expansion K before
choosing the core radius. The sampling radius comes last.
The finite-net proof uses strict clearance only above the
claimed threshold. Checked both resource equalities and the
uniform terminal-time argument; gamma=pi/2 is excluded.
For equality use the strict time test (the other two cannot
apply at these gaps). Check that a bump in projected directions
is realized by moving just one endpoint, then attach the
deformation to the terminal time slice. Norm saturation
holds on each ray by one-dimensional differentiation and
Fubini, not by assuming planar differentiability on it.
Time zero is a limit of differences only.

10:17–10:19. Pauli matrix calculation of the new chart:
128 cases, axial error below 3e-29, whereas D0=0 fails in
42 cases. Test coefficient D0=8 is only for these data.
Separately integrated the forced body tangent in matrix
form by 8-point Gauss quadrature at 80 digits. The scaled
two-ray discrepancy has the predicted positive sign even
at tan(gamma)=7/3, at the smallest test angle 0.0001 degree
and at 120 degrees (u=3.8). Reversing radii makes it negative,
as does taking equal radii. Re-expanded the sine term as
CS(g sin f - f sin g) sin xi, checked the derivative of the
ratio in u at 4,120 degrees and both angle ranges. The
quadratures and differences are diagnostics only. No claim
of optimality of the gap cutoff, explicit uniform range of
delta, or attainment decision at smaller gaps.
