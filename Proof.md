# When can LISA distinguish a phase-transition spectrum?

Jing-Hong Han · College of Science, China Agricultural University

## Interpretation of the question

[Physics Commons PC-13055](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13055) asks for identification against competing spectra, beyond detection against a foreground-only hypothesis. A unique prior-independent region cannot be specified. Below I give an exact overlap obstruction and a reproducible conditional region for a 240-point physical design. The analytic Bayes factors are for a joint Gaussian approximation to frequency-binned data. This is a forecast with data set to their mean. It gives neither detection probabilities nor a result from observed data.

## 1. A prior-dependent obstruction

Write $Z_j$ for evidence under a normalized hypothesis $j$. Suppose a competing prior assigns mass $w$ to spectra whose pushforward to the detector is distributed identically to hypothesis $j$, including the nuisance prior. Then $Z_{\rm alt}\ge wZ_j$ pointwise. This holds for any likelihood, observation time or detector geometry. Thus $B_{j,\rm alt}\le1/w$.

This occurs in the template comparison itself. Define the smooth broken power law normalized at its break by

$$F(x;a,b,d)=x^a[(1+x^{1/d})/2]^{(b-a)d}.$$

The collision template of [Caprini et al.](https://arxiv.org/abs/2403.03723) has $(a,b,d)=(2.4,-2.4,1/1.2)$. These parameters are in the phenomenological inflationary search family of [2407.04356](https://arxiv.org/abs/2407.04356), section 2.3. Our explicit inflation bank assigns this component $1/17$ with the same amplitude and frequency laws. For collision alone, the Bayes factor against that bank therefore never exceeds 17. For a PT prior split equally between collisions and fluid, beating that bank by 100 requires $Z_{\rm fluid}>183 Z_{\rm inflation}$. This is a constraint on spectral identification. A particular microscopic inflationary model need not realize every phenomenological shape. A continuous slope prior with no atom on the shared shape does not inherit the factor 17.

More generally, if an alternative of evidence $Z_0$ is extended by a mixture weight $e$ of exactly indistinguishable PT spectra, an original factor $B=Z_{\rm PT}/Z_0>100$ remains above 100 exactly for

$$e<\frac{0.01-1/B}{1-1/B}.$$

The last column of the reference tables gives this critical weight for the closest competitor, or zero if the original criterion fails. This is a sensitivity calculation. It does not posit a new physical source.

## 2. Frequency experiment

Use stationary equal arms $L=2.5$ million km, first-generation Michelson combinations, the orthogonal A, E, T basis, and the full $10^{-5}$ to 0.5 Hz band. Use four effective Julian years, with a three-year variant. Work in $10^{-12}$ units of $h^2\Omega$. Divide each channel by its isotropic response. For equivalent strain noise multiply by $10^{12}4\pi^2 f^3/(3H_{100}^2)$, where $H_{100}=100$ km/s/Mpc.

### Stable sky response

Use the [one-way Doppler response](https://lisa-simulation.pages.in2p3.fr/gw-response/model.html) for a static triangle. Take $x=2\pi fL/c$, $D=\exp(-ix)$ and directed sides numbered cyclically, with unit vector $u$ and midpoint $r$ in arm-length units. For propagation direction $k$ and tensor polarization $e^P$, the two link responses up to a common unit phase are

$$
 Y_\pm^P=\frac{-ix}{2}\, (u^T e^P u)\,e^{-ix k\cdot r}\,
 {\rm sinc}\left(\frac{x(1\mp k\cdot u)}2\right),\qquad {\rm sinc}(a)=\sin(a)/a .
$$

This is the difference of the two endpoint wave phases divided by twice the directional factor. Strip the common $1-D^2$ from the Michelsons. At vertex $i$, take the incoming previous-side round trip $Y_{i-1,+}+D Y_{i-1,-}$ minus the next-side round trip $Y_{i,-}+D Y_{i,+}$. Call the resulting channels $X,Y,Z$. Use $(Z-X)/\sqrt2$ and $(X-2Y+Z)/\sqrt6$ for A and E. Their isotropic powers agree. The symmetric combination has a further exact factor,

$$ \frac{X+Y+Z}{\sqrt3}=(1-D)\sum_i(Y_{i,+}-Y_{i,-})/\sqrt3. $$

Cancel it analytically in both signal and noise powers. This avoids falsely large sensitivity near zeros of the T channel. Square, sum over plus and cross and average over the sphere. The code integrates in cosine polar angle with Gauss–Legendre quadrature and in azimuth with a periodic trapezoid. Denote the reduced powers by $R_A,R_T$. The A low-frequency limit satisfies $R_A/(4x^2)\to9/20$.

With $c_x=\cos x$, the reduced channel noise before dividing by these reduced powers follows the [LISA Data Challenge AET transfer functions](https://lisa.pages.in2p3.fr/LDC/_modules/ldc/lisa/noise/noise.html),

$$
 N_A=8(1+c_x+c_x^2)S_{\rm TM}+2(2+c_x)S_{\rm OMS},\qquad
 N_T=4(1-c_x)S_{\rm TM}+2S_{\rm OMS}.
$$

Use the noise spectra in [2407.04356](https://arxiv.org/abs/2407.04356), equations 3.6–3.7, with acceleration $3$ fm/s² and optical $15$ pm per square root Hz, knees 0.4 and 8 mHz for acceleration and 2 mHz for metrology. The optical knee also agrees with [2405.03740](https://arxiv.org/abs/2405.03740), equation 3.8. For a convention check only, the geometry run uses the cancellation of the printed angular factors on noise and signal in equations A.1–A.5 of the phase-transition paper. This yields reduced powers $4x^2$ and $2x^2/(1-c_x)$ for the formulas above. It is deliberately kept separate.

For the two foregrounds use Caprini et al., equations 3.10–3.12 and Table 2. The extragalactic component is $10^{-12.38}(f/0.001)^{2/3}$ and the Galactic component, using Hz numerically, is

$$
 10^{-7.84} f^{2/3}[1+\tanh((f_k-f)/0.00067)]\exp[-(f/f_1)^{1.56}]/2
$$

with $f_k=10^{-2.49}T_{\rm yr}^{-0.37}$ and $f_1=10^{-2.72}T_{\rm yr}^{-0.15}$. Use the mission-averaged Galactic template, ignoring annual modulation.

### Marginal likelihood

For each injection $s$ subtract the nominal channel noise and foreground power from the mean data, giving $y=s$ repeated in all channels. On logarithmic frequency cells, the fixed conditional band-power variances are $(N+G+E+s)^2/(T_{\rm obs}\Delta f)$. Here $N$ denotes the channel noise in energy units, $G,E$ the two foregrounds. A and E have equal response and variance and independent samples. They can be combined by doubling their inverse variance. Use the same frozen variances for **every** competing likelihood at that design point. This is a local Gaussian forecast, with the signal's sampling variance included. The experiment does not model the parameter dependence of the full periodogram likelihood or the exact low-count distribution in the sparsest cells.

Let $W$ be the resulting diagonal precision. Model the nuisance offset as $U\theta$ for $\theta\sim{\cal N}(0,I_4)$. The columns of $U$ are $0.40$ times acceleration noise power, $0.40$ times optical noise power, $0.21\ln(10)$ times the Galactic template and $0.17\ln(10)$ times the extragalactic template, common across channels. These are first-order power uncertainties from Table 2. The wide variant doubles the widths. They are signed linear calibration errors. This approximation does not enforce positivity of each perturbed component at remote prior tails. Integration gives the common precision

$$P=W-WU(I+U^TWU)^{-1}U^TW.$$

For a spectral shape $t$ at fixed break define $g=t^TPt$, $d=t^TPy$. Relative to no cosmological signal, amplitude $b$ gives likelihood ratio $\exp(bd-gb^2/2)$. Use a proper scale mixture with equal weights on twelve half-normal distributions of widths $\tau=10^{-5},\ldots,10^6$ in our scaled units (powers of ten in unit log steps). This spans scales $10^{-17}$ to $10^{-6}$ in physical units. Completing the square gives each integrated likelihood ratio

$$
 B_\tau=\frac{2\Phi(z)}{\sqrt{1+\tau^2g}}\exp(z^2/2),\qquad z=d/\sqrt{g+\tau^{-2}} .
$$

Average these ratios, then integrate with a log-uniform break in $[10^{-6},1]$ Hz. The common factor from nuisance integration cancels across hypotheses. Shapes are marginalized by arithmetic means of evidence, computed in log space. The break and scale laws are deliberately shared. They are geometric reconstruction priors, separate from the physical parameter grid used to generate signals. The comparison does not impose a prior probability on the thermodynamic grid points.

## 3. Spectra and priors

**Thermodynamic design.** The injection grid uses $g_*=106.75$, $c_s=1/\sqrt3$ and $b_H=\beta/H_*$. Use
$H_0^*=1.65\times10^{-5}(g_*/100)^{1/6}(T_*/100\,{\rm GeV})$ Hz and $F=1.64\times10^{-5}(100/g_*)^{1/3}$, including the factor of $h^2$. The fluid grid is the Cartesian product

- $\alpha\in\{0.04,0.10,0.20,0.30\}$,
- $b_H\in\{20,60,180,540\}$,
- $T_*/{\rm GeV}\in\{20,100,500,2500\}$,
- $v_w\in\{0.88,0.94,0.99\}$.

All these fluid points lie on the detonation side of the bag-model Jouguet boundary. Set $K=0.6\,\kappa\alpha/(1+\alpha)$ using the detonation efficiency interpolation in [Espinosa et al.](https://arxiv.org/abs/1004.4187), equations 97, 98 and 100. We identify the strength input with their nucleation strength for this forecast. Write $R=(8\pi)^{1/3}v_w/b_H$ for $H_*R_*$, $\Delta_w=(v_w-c_s)/v_w$, and $t_s=\min(1,R/\sqrt{3K/4})$. Adopt Caprini et al. equations 2.8–2.14 and 2.23–2.25. Define the double broken power law normalized at the second break by

$$
 G(x;r,n,a,b)=x^3
 \left[\frac{1+(rx)^a}{1+r^a}\right]^{-2/a}
 \left[\frac{1+x^b}{2}\right]^{(n-1)/b},
 \quad x=f/f_2,\quad r=f_2/f_1.
$$

The sound component uses $f_1=0.2H_0^*/R$, $f_2=0.5H_0^*/(R\Delta_w)$, $(n,a,b)=(-3,2,4)$ and energy at the second break
$F(0.11)K^2t_sR(\sqrt2+2r/(1+r^2))/\pi$. Add the MHD spectrum with fixed turbulent fraction 0.1, $o=0.1K$, $f_{1m}=\sqrt{3o/4}H_0^*/(2R)$, $f_{2m}=2.2H_0^*/R$, $(n,a,b)=(-8/3,4,2.15)$ and energy $F(0.00437)o^2R^2$. This uses the approximate double-break model throughout. Its high-turnover-time extrapolation and fixed turbulence efficiency are modeling uncertainties. The 48 different fluid shapes (all combinations except temperature) are equiprobable, and normalized by their **sum** at the sound second break. Temperature rescales both frequencies.

For the separate ultrarelativistic collision scenario use $v_w=1$, $\alpha\in\{1,3,10\}$ with the same four inverse durations and temperatures, giving 48 more points. Use the shape in section 1, break $0.11H_0^* b_H$ and energy $0.05F[\alpha/(1+\alpha)]^2/b_H^2$. This extrapolates the strong-transition template to moderate strength, as a phenomenological injection. The PT evidence always marginalizes over both mechanisms, with equal total weights on the fluid and collision branches.

**Reference competitors.** Each comparison uses the same nuisance integral. The individual hypotheses, in addition to no cosmological signal, are

- Inflationary broken power laws with the five shapes $(2.4,-2.4,1/1.2),(4,0,1),(2.65,-2.1,5.3),(1,-3,0.25),(3,1,0.5)$ and the 12 shapes $\{1,2,3\}\times\{-1,-3\}\times\{0.25,1\}$, all in the convention of section 1. The second and third are the shape parameters of the two benchmarks in section 4 of [the inflation study](https://arxiv.org/abs/2407.04356). The last two named shapes include the two isolated break limits of the acoustic spectrum.
- Domain walls with $[(3+b)/(b x^{-3/c}+3x^{b/c})]^c$ for $b\in\{0.5,0.75,1\}$ and $c\in\{0.3,1.65,3\}$. This uses [the prominence study](https://arxiv.org/abs/2509.04384), equation 3.12.
- Localized lognormal spectral bumps $\exp(-\ln^2 x/(2s^2))$ with $s=0.2,0.5,1$, as a phenomenological alternative.
- A constant plateau. Its redundant location prior integrates to unity.

Each list is averaged with equal weights inside the corresponding hypothesis. The criterion is pairwise, requiring a PT evidence ratio **strictly greater than 100 against each**. It is not a posterior odds threshold for a composite of all possible cosmological backgrounds.

**Expanded competitors.** The reference bank is sparse in shape. To test dependence on it, take all reference-positive points on the base grid. For each, use three starting shapes and L-BFGS-B to maximize $(t^TPy)_+^2/(t^TPt)$ over both slopes in $[-10,10]$, smoothness $[0.1,10]$ and log break in the reconstruction interval. This optimization is a way to find difficult examples. It need not find global optima. Keep just the three shape parameters, then integrate over break and amplitude afresh. Pool the resulting 21 shapes with equal weights, fix the bank for all injections and repeat on the fine grid. Also test its half-and-half mixture with the original inflation bank. Requiring a win over both constituents already implies a win over this mixture.

This is an adversarial sensitivity study designed from noiseless grid points. It is not evidence from fitting a prior to noisy data. For a real analysis the competing priors would have to be specified before looking at data. A denser or differently weighted physical prior could further change the answer.

Also compare with six small-loop cosmic-string shapes from the expression after equation A.16 in [the cosmic-string study](https://arxiv.org/abs/2405.03740). Use $G\mu=10^{-11},10^{-10},10^{-9}$, $\alpha_{\rm loop}/(\Gamma G\mu)=0.3,0.9$, $\Gamma=50$, cusp index $4/3$, $h=0.68$, $\Omega_m=0.31$, $\Omega_r=9.2\times10^{-5}$. The radiation and matter loop coefficients are proportional to 5.4 and 0.39. The common normalization drops out. Sum the first 64 modes in the harmonic numbers exactly and apply Euler–Maclaurin through the third derivative for the remainder up to the integer cutoff. Normalize each at 1 mHz and marginalize a free amplitude with the same scale mixture. The free amplitude decouples shape and normalization. This bank does not cover large loops, temperature steps in relativistic degrees of freedom or an arbitrary string network.

## 4. Numerical validation

The main run uses 720 logarithmic detector cells and 40 by 80 sky nodes. The lower resolution uses 360 cells and 32 by 64 sky nodes. Use midpoint frequencies in log space and exact cell widths in Hz for mode counts. For the log-break evidence construct a cubic spline of log evidence on 1024 intervals (512 in the base run). Discard cells whose endpoint maximum plus the maximum absolute second derivative in unit-cell coordinates divided by eight lies 44 log units below the sampled maximum. The interpolation error inequality on a unit cell bounds the cubic by that expression. This controls pruning of the interpolant, not the interpolation error relative to the physical integrand. Apply composite midpoint integration within each retained cell, with four substeps when the sum of absolute nonconstant coefficients is at most one and 64 otherwise (32 in the base run). The code uses stable log sums.

The ordinary and refined calculations have identical detection and identification decisions at all 240 points in both bank comparisons. The auxiliary refinement program uses Gauss–Legendre rules on the same spline near the decision region. The independent checks also integrate amplitudes directly after translating a Gaussian, explicitly invert a full A,E,T covariance, test the shared inflation and collision shape, compare harmonic sums against direct summation, and check sky resolution at response nulls.

A preliminary calculation combined a smooth high-frequency approximation for the T response with an exact noise transfer. Its predictions changed with detector resolution because the approximate response missed zeros near multiples of $c/L$. All reported primary results instead use the explicit link response with the common null removed. See [the log](log.md) for diagnostics. The geometry sensitivity case follows the separate printed-factor convention described in section 2.

## 5. Which points pass?

The reference condition is $\min_j\ln(Z_{\rm PT}/Z_j)>\ln100\approx4.60517$. The exact grid classifications for this numerical model are in [fine.csv](tables/fine.csv) and [stress_fine.csv](tables/stress_fine.csv), with zero-based IDs. The [shortlist](tables/region.csv) gives every reference-positive point and the expanded-bank decision.

|Four-year comparison|Fluid, out of 192|Collision, out of 48|
|---|---:|---:|
|Foreground and noise only|68|35|
|All reference competitors|21|0|
|All expanded competitors|7|0|

For the seven expanded-bank positives, $T_*=2500$ GeV in every case. The other parameters and weakest natural log evidence ratios are

|ID|Strength|Inverse duration|Wall speed|Reference|Expanded|
|---:|---:|---:|---:|---:|---:|
|99|0.20|20|0.88|23.371|18.584|
|103|0.20|20|0.94|20.780|18.049|
|107|0.20|20|0.99|20.488|12.481|
|147|0.30|20|0.88|64.833|62.045|
|151|0.30|20|0.94|73.953|57.926|
|155|0.30|20|0.99|88.367|46.020|
|159|0.30|60|0.88|84.772|6.897|

A counterexample to using the reference bank alone is ID 167. Its minimum log factor falls from 139.225 to 2.413 under the expanded comparison. The high reference evidence against a few shapes did not ensure a unique interpretation.

The lower-resolution and fine reference decisions agree everywhere. Their largest change in weakest log factor is 0.01447. For the expanded comparison the corresponding number is 0.02153 rounded up. The smallest absolute fine-grid margins to the threshold are 0.120 and 0.916, respectively. Higher-order integration of the location evidence on 53 points changes the respective minimum log factors by at most 0.00094 and 0.00025. This controls some numerical sensitivities within the chosen approximation. It is not an accuracy bound for the underlying experiment. In particular, very large individual log factors against the foreground-only model are sensitive to the likelihood approximation.

With the original reference competitors, three years give 99 detections and 19 identifications. Doubling all calibration widths gives 103 and 20. The alternative printed geometry-factor convention gives 181 and 61, a substantial response sensitivity. I use the explicit link integral for the primary results. There are 19 reference-positive points common to all five numerical settings.

The same expanded bank (including the fixed 21 adversarial shapes) leaves six points at three years, seven with doubled widths, and 35 under the alternative geometry convention. Its intersection across all five settings is IDs 99, 103, 107, 147, 151 and 155. Those are the two strengths 0.2 and 0.3 at inverse duration 20 and temperature 2500 GeV, for each of the three sampled speeds.

## 6. Scope

The restricted numerical verdict is conditional on the competition, shape weights, calibration approximation, instrument response, ideal equal arms and an isotropic background. The forecast is a comparison at mean data, not a count of independent mock missions. The ratio 7/240 has no frequency interpretation under a physical population prior. Motion, anisotropic foregrounds, nonstationary noise, uncertainty in the acoustic spectrum, partially resolved sources, resonant features beyond the tested shapes and a full non-Gaussian likelihood can change it. The finite grid does not classify points between the listed samples. With a different family of priors there need not be any fixed universal region, as the overlap inequality shows.
