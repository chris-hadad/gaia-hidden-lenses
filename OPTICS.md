# How two skies can give the same image

[Guide](README.md) · [Experiment](EXPERIMENT.md) · [Known optics](CALIBRATION.md) · [Checks](checks/README.md)

Consider a camera with two calibration uncertainties. We may be slightly wrong about how much light it records. We may also be wrong about how far a point spreads. **If both uncertainties are large enough, a central source can disappear from the evidence even with perfect, continuous images.**

This is a mathematical experiment. The [numerical power study](CALIBRATION.md) fixes the blur and asks a different question. We have no evidence that SPHEREx has either of the particular blur patterns constructed below.

## A three-line construction

Put two equal stars at positions −a and a, each with flux density C. Add a source of flux density F at zero in the second explanation. Normalize the two arrangements to unit total light.

```math
 U=\tfrac12(\delta_{-a}+\delta_a),\qquad
 W_p=(1-p)U+p\delta_0,\qquad p=\frac{F}{2C+F}.
```

Here δ denotes a unit point at the indicated position. For the pair, let the extra optical blur have shape W. For the triple, let it have shape U. The two resulting light distributions coincide after normalization, since convolution commutes.

```math
 U*W_p=W_p*U.
```

For example, both distributions put weight p/2 at each of the two original star locations, and the rest at the center and twice the original distance. A common Gaussian blur preserves equality. To match the total flux too, multiply the pair by one plus e and the triple by one minus e, where

```math
 e=\frac{F}{4C+F}.
```

When each neighbor is 50 times the central source, the required change on each side is **1/201**, or about **0.4975%**. Both images are made of nonnegative light. Try the [light profiles](blend.html) at several separations.

The equality holds at nonzero separation. It survives ordinary downstream operations, including a common pixel grid, cropping, a change of subpixel position and integration through the same filter. With the same law for the remaining measurements, equal light gives equal evidence. A separate measurement of gain or blur can invalidate the construction.

## How little blur could suffice?

Assume the whole noiseless continuous profile is available, a is positive and the extra blur is a symmetric probability distribution followed by a known Gaussian core. The extra blur can differ between explanations. Let v bound its second moment along the line of stars in each. For any F greater than zero, the smallest possible v for an exact match is **a squared**, however faint the central source.

To see why, let B₀ and B₁ be the extra blurs for pair and triple. Divide out the Fourier transform of the Gaussian, which is nonzero everywhere. Equality requires

```math
 \cos(at)\widehat B_0(t)=[(1-p)\cos(at)+p]\widehat B_1(t).
```

At the first zero of the cosine the triple's blur must itself have a Fourier zero. Use the elementary inequality

```math
 \cos(\pi x/2)\ge\frac{\pi}{4}(1-x^2).
```

The difference is even. For positive x its derivative has the sign of x minus sin(πx/2). That sign is negative up to 1 and positive afterward. Equality holds only at ±1. Average the inequality with x equal to a random displacement from B₁ divided by a. The cosine averages to zero. Therefore the mean square displacement must be at least a squared. The construction above attains that value. With smooth densities one can approach the same threshold by adding the same arbitrarily small Gaussian blur to both sides.

This argument belongs to the family of [first-zero bounds](https://www.numdam.org/articles/10.1016/j.crma.2003.11.028/). A noisy camera may be almost blind at the required spatial frequency. A finite aperture can even remove it. The necessity argument does not automatically apply to sampled images.

## One response across the spectrum

How much must the blur and gain be allowed to change **with wavelength**? Let C and F vary while positions stay fixed. Assume C and F are positive across a closed wavelength interval and the spectra are continuous. At each wavelength allow gain between 1−e and 1+e, with e less than 1. Let s bound the range of its natural logarithm. Let h bound the range of the extra blur's second moment and v bound that moment itself. Each explanation gets these same limits.

Define

```math
 r=F/(2C),\quad L=\log(1+r),\quad R=a^2(p_{\max}-p_{\min}).
```

In this continuous experiment, the sharp conditions for exact equality are

```math
 e\ge\frac{r_{\max}}{2+r_{\max}},\qquad
 2s\ge L_{\max}-L_{\min},
```

```math
 v\ge a^2,\qquad 2h\ge R,\qquad h+v-a^2\ge R.
```

### Necessity

The ratio of gains must be 1+r. Take the largest ratio and then the range of its logarithm. The Fourier argument gives the blur floor at each wavelength. Variances add under convolution, so the difference of the extra blur moments, triple minus pair, must equal p times a squared. Its range cannot exceed twice h. The triple's moment has to stay between a squared and v, so the range of the difference also cannot exceed v minus a squared plus h.

### Sufficiency

Choose the two log gains as follows.

```math
 \log g_0=\log(1+e)+(L-L_{\max})/2,
```

```math
 \log g_1=\log(1+e)-(L+L_{\max})/2.
```

The largest possible ratio fits, both gains stay in range and their separate log ranges are half the range of L. For the blur, add a common symmetric probability kernel Q at each wavelength. Choose its variance to rise linearly from zero at the smallest p to b at the largest p, where

```math
 b=\max(0,R-h).
```

Use zero variance throughout for constant p. Set the pair's blur to W convolved with Q and the triple's blur to U convolved with Q. The two images still agree. The two blur moments have ranges R−b and b. Neither moment exceeds a squared plus b. The inequalities ensure that these choices fit.

## Why rotation matters

Suppose the blur is fixed in detector coordinates and the two-dimensional image is rotated. For pair direction u of unit length, equality of covariances requires the difference of the two additional blur covariance matrices to be

```math
 p a^2 u u^\mathsf{T}.
```

A reversal by 180° leaves this matrix unchanged. The symmetric construction repeats. A different direction at the same wavelength changes the required matrix. Its change in operator norm is p times a squared times the absolute sine of the rotation angle. That follows from the eigenvalues of the difference of two unit line projections. A 90° rotation gives the largest change.

If the response can change freely between views, the new blur can absorb the new direction too. A measured transfer constraint is crucial. The proof establishes a way to challenge claims about resolution. It does not show that actual instruments take advantage of this freedom, or that every allowed blend survives an independent view.
