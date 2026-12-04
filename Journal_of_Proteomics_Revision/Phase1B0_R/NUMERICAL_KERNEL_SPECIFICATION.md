# Version2 numerical kernel specification

Status: numerically qualified for fixed-input projection within the tested domain; bootstrap statistical qualification is pending. Implementation: code/kernel.py, sha256 `370cacbeca3ee8c23dfabe26b21f9e291da4dd455bc3587162474f12454549ee`. Geometry rules and source hashes are frozen separately from historical estimators.

## Identical inputs and estimand

Raw columns are [log2(G), principal-transcript proportion P, WES purity, CNV]. Each uses population SD and is standardized using the same rounded float64 matrix across every compared method. Add an intercept, giving X=[1,z_logG,z_P,z_purity,z_CNV]; M0 takes columns0,1,3,4. No algorithm-specific restandardization is permitted for a given fit. Deleting a case recomputes centering/scaling from the retained raw predictors, consistent with the historical rule. Fixed gene membership and denominator remain mandatory. Deleting a case outside a gene mask leaves that gene's fit unchanged.

Use the original SD eligibility rule SD_j>1e-8 max(1,max|x_j|), original rank cutoff max(n,p) epsilon s_max and original raw-P residual-RSS rule RSS_P>1e-18 max(1,P'P). A valid rank is necessary but is not a numerical-accuracy certificate. Do not tighten the historical rank rule to remove genes. Refer to the frozen dimension/epsilon screening regions in REAL_DESIGN_CONDITION_REPORT.md.

## Shared stable projection

For indicator≤1e-8, form a column-pivoted Householder QR basis Q0 for M0. Residualize standardized P against Q0 twice; normalize to unit v. For indicator>1e-8, construct Q0 and v with100-decimal-digit two-pass modified Gram–Schmidt on the **same float64 X**, then cast the accurate orthonormal vectors to float64. This computes high-precision geometry once per fixed design, not for every simulated outcome. Compare MP100 and float64 ranks using the same original cutoff; a disagreement stops the design. The original three designs pass that rank check, including all deletion fits.

Require max absolute Q0'Q0−I, Q0'v and v'v−1≤1e-12; require M0 leverage h_i<1−epsilon. Project every response through the same geometry: fitted0=Q0Q0'y; r0=y−fitted0, with one additional Q0 re-projection; t=v'r0; r1=r0−vt. Compute RSS0=r0'r0, RSS1=r1'r1, partial R²=t²/RSS0. This avoids subtracting independently fitted ill-conditioned predictions. Require |(RSS0−RSS1)/RSS0−partial R²|≤1e-10 and partial R²≤1+1e-10. Do not clip out-of-range estimates to hide failures.

Require finite inputs and RSS0>64n epsilon max(y'y,tiny). This is an explicit **new** response-accuracy domain restriction, not a retrospective change to historical results. If any raw-scale eligibility, rank, leverage, orthogonality, RSS or consistency check fails, retain NA and stop inference for that fixed target. No recursive removal, altered denominator or cancer substitution is permitted. Tiny synthetic response residuals may fail even with a well-conditioned design; no real response was inspected here.

## Independent reference and acceptance

MP50 and MP100 two-pass orthogonalization must agree within1e-35 in partial R² on the three reconstructed designs. A separate MP100 normal-equation/LU fit of M0 and M1 must agree with MP100 orthogonalization within1e-60. Normal equations are used only as an independent high-precision check, never as the production float64 solver. Each exact float64 input is converted directly to arbitrary precision; this does not recreate unrounded source measurements.

All compared implementations use the same X, synthetic y and RSS definition: NumPy SVD coefficients and SVD projectors, SciPy gelsd/gelss, pivoted QR, FWL, historical QR, new geometry and independent MP references. Explicit SVD cutoffs match the original max(n,p)epsilon rule. SciPy documents the singular-value cutoff and drivers in its [least-squares documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.lstsq.html); the [mpmath matrix documentation](https://github.com/mpmath/mpmath/blob/master/docs/matrices.rst) describes its arbitrary-precision linear algebra. Numerical results, not driver names, determine acceptance.

## Adjudication and Jackknife qualification

For epsilon perturbations1e-10,1e-12,1e-13, reference partial R² is approximately0.0005670791612078059,0.0005672695825487946,0.0005692131127002959. MP50/MP100 agree to better than1e-41; independent MP100 methods agree to better than1e-90. Neither historical QR nor ordinary SVD meets the1e-10 absolute agreement limit consistently. Original ranks remain5: the discrepancy is not caused by discarding singular values under the original threshold. Conditioning degrades the calculated subspace and coefficient-based fitted values; independent M0/M1 fits can amplify the problem.

The actual production class passed all3 full fits and270 deletion fits against the MP100 reference, maximum absolute partial-R² error 2.45492e-18. Tests include rank agreement, restandardization and fixed-input projection. They do not recompute historical statistical Jackknife confidence intervals or establish bootstrap Type-I control.

One-ULP perturbation of a standardized CNV input changes reference partial R² by about2.76e-10,2.76e-8 and2.76e-7, respectively. A one-ULP P change in the tested location changes it by only about2e-20. These examples implicate near-collinear nuisance geometry and input sensitivity rather than a generally tiny residual P. High precision adjudicates a fixed rounded matrix; it cannot remove sensitivity to uncertainty in that input. The real-design audit finds no such condition-number region. Results and all synthetic M0 residuals are preserved in results/; historical estimates are untouched.
