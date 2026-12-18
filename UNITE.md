# Which observations form this experiment?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**2,884 unanchored rows, 2,742 different candidate keys and 2,647 distinct corrected redshifts.** The numerical law is the independent combination of the [specified acoustic block](REFERENCES.md) with one [Unite release](REFERENCES.md#unite-and-the-unbinned-forecast). The comparison uses hypothetical means. There is no fit to the measured supernova or acoustic distances.

[Reproduce the checks](checks/README.md#checking-the-unbinned-forecast) · [Two readers](checks/unbinned/fixed.py) · [Power and decision](UNBINNED.md)

## From guide to eligible rows

The [Unite distribution](REFERENCES.md#unite-and-the-unbinned-forecast) has one nominal unanchored Hubble diagram paired with an inverse covariance. Its short guide describes a CSV. The actual likelihood points to the text file. It has ten introductory comment lines and ten fixed-width fields per data record, including the row prefix. The header also contains a third redshift field and a separate velocity error field. We first checked all column names and positions, then used only the two specified redshift fields, the total precision and temporary equality groups. The full reader checks the exact file hashes. We did not use the supernova magnitudes, their central distance estimates, individual light curves or the extended metadata product.

The nominal table and the precision agree in count. The 2,884 final rows also agree with the last line of Table 3 in [Camilleri et al.](https://arxiv.org/html/2609.05053v2). There is a discrepancy within that table. A count falls from 3,507 to 3,349 with 58 reported removals. That leaves 100 unaccounted for in this subtraction. We have no correction from the authors. Only the reported active product can be verified here. Neither the effective number of independent observations, the number of unique physical events nor the original selection flow is identified by that final number.

| Retained rows | Rows | Omitted | Keys | Distinct redshifts | Spline rank before offset |
|---|---:|---:|---:|---:|---:|
| All nominal, $0<z\le2.4$ | 2,884 | 0 | 2,742 | 2,647 | 23 |
| $z>.0233$ | 2,566 | 318 | 2,515 | 2,440 | 23 |
| $z>.10$ | 2,197 | 687 | 2,197 | 2,144 | 22 |
| $z<.85$ | 2,788 | 96 | 2,646 | 2,551 | 18 |
| First eligible per key | 2,742 | 142 | 2,742 | 2,647 | 23 |

No loss to the domain cut or the spline's high-end convention. Exact printed endpoints and half-print-unit perturbations of membership changed none of the three redshift cuts. These are checks on representation, not bounds on redshift error. The two redshift columns differ in 2,879 rows. Equation 4 uses the observed heliocentric prefactor on both sides so it cancels. Only the corrected redshift enters the integral. No reconstruction of the underlying velocity field. No data-driven bias or selection re-estimation.

The two parsers agree in original order on both frames and the entire equality partition. They use different tokenization and local hashes. The key multiplicities are 2,631 single, 82 double, 27 triple and two quadruple. All 175 pairs within repeated keys have the same two redshifts. No redshift cut splits a repeated key. The first-per-key control deliberately splits 111. All 175 same-key correlations are positive, 124 above .20, with median .3031. Shifting both covariance indices by one row cyclically gives 109 positive, 26 above .20 and median .00791. There is real order information besides the count. This check cannot verify every pair of file labels, establish that keys exhaust all aliases or prove the origin of an individual correlation. No join to other metadata. Preserve the correlations even between different keys.

## Total error and order

The guide, likelihood and independent reader agree on the packed upper triangle of **total precision**. Two uncompressed numeric arrays, dimension and 4,160,170 binary64 entries. No code, pickle or further members. Compared the manual payload, row formula and numerical array readers, both inverse products and marginal solves. The unit is inverse squared magnitudes. All 2,884 diagonal SDs of the recovered covariance lie between .0633 and 1.495 magnitudes. No factorization into measurement and systematic components was distributed alongside that inverse. No extra variance added from the text. Duplicates are part of the publisher's statistical error. Attribution of particular modes remains open. The imposed extra step is a stress outside this law.

A signed, redshift-dependent response or covariance under other histories is unverified. No effective locations from a binned plot are used. Both the numerical precision and the interpretation as common Gaussian noise are held fixed across the comparison. [Controls](checks/README.md#checking-the-unbinned-forecast) recover both early-curve matches, the exact rescaling and the [two changes between knots](SYSTEMATICS.md#what-could-change-inside-a-bin). The wrong fixed brightness would turn the increasing rescaling into 37.52 noise units, from zero with the offset. Against the first and second within-cell pair the direct and compressed separations are 1.2955 versus 1.1941, and .23394 versus .15437. These are other examples inside the null family. The [dimension result](COMPRESSION.md) explains why just evaluating two curves at the knots would miss both effects entirely.

## Numerical safeguards

The two-axis inverse checks support a positive definite law without any discarded mode. [Computation](checks/unbinned/audit3.py). Write $P$ for the symmetric input, $R$ the proposed upper factor and $V$ its proposed inverse. Bound the infinity norms of $P-R^tR$ and $I-RV$ including multiply-add error by $`3.39\,10^{-8}`$ and $`7.05\,10^{-10}`$. Then $\lambda_{\min}(P)$ is at least $`(1-\|I-RV\|_\infty)^2/(2884\|V\|_\infty^2)`$ minus the first residual. This exceeds .000012. For the computed symmetric inverse $C$, $`\|PC-I\|_\infty<1.86\,10^{-8}`$, hence $`\|P^{-1}\|_\infty\le\|C\|_\infty/(1-1.86\,10^{-8})`$. The improved lower eigenvalue is above .1225 and $`\|P\|_\infty<1136`$. The condition number is below 9,264. Since $PC$ has the spectrum of $P^{1/2}CP^{1/2}$, the relative covariance error on **every** direction is bounded by that residual. This passes to marginals.

Compute a marginal inverse by subtracting the omitted Schur term in $P$. Check against the principal **covariance** after inversion. The largest row-sum residual on any selection was below $`9\,10^{-13}`$ before roundoff padding. Simply slicing precision gives a different matrix, by over 247 in maximum row-sum norm on the .10 cut. No row sorting without both axes. The [exact rank and two bases](checks/unbinned/experiment3.py) agree, with overlap errors below $`2\,10^{-14}`$ and maximum recovery error below $10^{-12}$ in the observed runs. See [numerical limits](PRECISION.md) and the [calibration comparison](UNBINNED.md).
