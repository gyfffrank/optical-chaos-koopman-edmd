# EDMD implementation and interpretation

`fitEDMD(X,Y,options)` takes matched scalar snapshot vectors, not a single
concatenation of unrelated trajectories. Each row of `PsiX` is a lifted sample.
The convention is `PsiY approximately equals PsiX*K`. Right eigenvectors satisfy
`K*v=lambda*v`, so the associated approximate eigenfunction is `Psi(x)*v`.

An economy SVD solves the least-squares problem without forming a Gram matrix.
The ridge parameter uses the objective

```text
||PsiX*K - PsiY||_F^2 / M + lambda*||K||_F^2.
```

Singular directions below the reported absolute tolerance are truncated. The
constant column, when present, is constrained to `K(:,1)=[1;0;...]` so that the
constant observable propagates exactly, including for ridge fits. The other
columns, including their constant coefficients, receive ridge regularization.
`conditionNumber=Inf` means the dictionary is numerically rank deficient;
`effectiveConditionNumber` describes only the retained directions. This does
not make unobserved directions identifiable.

Polynomial and Chebyshev dictionaries contain the state itself, giving an exact
state decoder. The optional trigonometric dictionary accepts phase samples in
radians; reconstructing the unwrapped phase requires an approximate fitted
decoder, since a globally single-valued unwrapped phase is not a periodic
observable. For phase experiments, predicting cosine/sine observables directly
is usually more meaningful than reconstructing an unwrapped phase.

`predictEDMD(model,x0,H)` returns an `(H+1)-by-numel(x0)` array. It computes
`Psi(x0)*K^h*decoder` for every horizon, without relifting the estimated state or
clipping predictions. Divergence or excursions outside the physical interval
remain visible as model errors.

The study uses separate initial conditions for training and validation.
Snapshot pairs are assembled inside each training trajectory, so there are no
artificial transitions between trajectories. Transients are retained to expose
fixed-point decay. Separate attractor-only fits illustrate rank loss when data
collapse onto a fixed point or periodic orbit. In a deterministic periodic
system, independently started trajectories eventually revisit the same orbit;
that is physical recurrence, not temporal sample leakage.

The spectral comparison overlays roots of unity for a period detected from
post-transient data. The four-state cyclic benchmark checks this independently
of the cosine map. Sensitivity results use fixed validation data and are
reported as diagnostics; they do not select a final degree or regularization
using those validation errors. Sample-count subsets are randomized selections
of valid pairs, using a fixed seed.

A finite EDMD matrix estimates a projection weighted by its sampling measure.
Changing transient weights, basis degree, sample count, or regularization can
change the spectrum. Off-attractor eigenfunction values are extrapolations.
For a chaotic regime, these matrix eigenvalues should not be identified
automatically with isolated eigenvalues of the true infinite-dimensional
Koopman operator. Long-horizon trajectory errors must also be interpreted in
light of sensitive dependence on initial conditions.
