# Stellar Photometry Fit: Model and Methodology

## 1. Select the Stellar Measurements

I use Zane’s **`20261106` EP3-v2 and EP4 catalogs**, matching stars by Gaia source ID across visits.

For the fit:

- Use stars with successful faint-v2 SED posteriors.
- Exclude a star on a detector if any of its measurements is flagged saturated.
- Remove `DO_NOT_USE` measurements and repeat-photometry outliers.
- Require at least two usable measurements per star/filter.

Stars do not need to appear in every visit. Approximately **560–900 stars** contribute to each detector fit.

## 2. Assign an Ice Thickness and Optical State to Each Measurement

Each measurement’s detector coordinates identify its 256-pixel tile. I use:

- That tile’s fixed clean-detector optical state.
- Its fixed ice-thickness history from the **`20261106` LED-based spline fits**.

The stellar-photometry fit does not refit the ice history or the underlying tile optical parameters.

## 3. Fit a Modulation of the Clean Complex Reflection

The quantity being modified is the **ice-free complex reflection coefficient**, including the detector’s AR stack.

For each tile, I calculate its clean reflection $r_{\rm clean}(\lambda)$ and apply the fitted detector-wide modulation:

$$
r_{\rm mod}(\lambda)
=
r_{\rm clean}(\lambda)
\exp\left[
\sum_j a_j B_j(\lambda)
+i\sum_j \phi_j B_j(\lambda)
\right].
$$

Here:

- $a_j$ are the fitted reflection log-amplitude coefficients.
- $\phi_j$ are the fitted reflection phase coefficients.
- $B_j(\lambda)$ are wavelength-dependent basis functions anchored to zero at the LED wavelengths.

The same modulation coefficients are shared across all tiles of a detector, while each tile retains its own underlying clean optical state.

For each observation, I then propagate the appropriate ice layer **on top of this modified clean optical boundary** and calculate the resulting substrate-transmitted power.

The ice itself is not independently modulated, and no additional modulation is applied to the final coated response.

## 4. Integrate the Response Over the Star’s Spectrum and Filter

For each star, filter, and visit, I reconstruct the star’s photon-spectrum shape from its posterior-median SED, including extinction.

The conversion from an energy spectrum is

$$
S_s^{\rm photon}(\lambda)
\propto
\lambda F_{\lambda,s}(\lambda).
$$

The implemented rate calculation is proportional to

$$
\boxed{
I_{sft}
=
\int
S_s^{\rm photon}(\lambda)\,
A_f(\lambda)\,
\frac{
P_{\rm mod}(\lambda,d_t,\mathrm{tile}_t)
}{
P_{\rm clean,unmod}(\lambda,0,\mathrm{tile}_t)
}
\,d\lambda
}
$$

where:

- $S_s^{\rm photon}$ is the star’s photon-spectrum shape.
- $A_f$ is the reference Roman effective-area curve.
- $P_{\rm mod}(\lambda,d_t)$ is the substrate power after propagating ice through the **modulated clean optical boundary**.
- $P_{\rm clean,unmod}(\lambda,0)$ is the original unmodulated, ice-free substrate power.

The integral is evaluated using a **5-nm wavelength grid**.

The calculation applies the wavelength-dependent response before integration, so the broadband prediction depends on the star’s spectral shape. Two stars observed through the same filter can therefore receive different modeled corrections.

The reference effective-area curve already includes a detector response. The power ratio is intended to replace that reference response with the modeled response, rather than multiply in another full detector efficiency. This assumes that the original clean optical power represents the baseline implicit in the effective-area curve and that relative substrate power adequately tracks relative detector efficiency.

## 5. Convert the Model into Predicted Magnitude Changes

For each star/filter, the code selects the **first scheduled visit as a numerical reference** and calculates

$$
\boxed{
p_{sft}
=
-2.5\log_{10}
\left(
\frac{I_{sft}}
{I_{sf,\mathrm{reference}}}
\right)
+
Z_{df,\mathrm{roll}(t)}
}
$$

where the roll offset $Z$ is:

- Zero before the roll.
- One fitted constant magnitude offset per detector/filter after the roll, beginning at EP4 pass 2. This is to account for different ZP of the star appearing on a new detector/ detector position (in lieu of an L-flat)

**The numerical reference is a model calculation, not an observed reference measurement.** The star does not need a usable observation at the first scheduled visit.

This reference simply establishes the zero point of the modeled magnitude-change curve. The unknown absolute magnitude is handled separately.

## 6. Fit the Model to Repeated Stellar Photometry


For each trial set of modulation coefficients and roll offsets, the code calculates one constant magnitude per star/filter:

$$
\boxed{
M_{sf}
=
\frac{
\displaystyle\sum_{t\in U_{sf}}
\frac{m_{sft}-p_{sft}}{\sigma_{sft}^{2}}
}{
\displaystyle\sum_{t\in U_{sf}}
\frac{1}{\sigma_{sft}^{2}}
}
}
$$

where:

- $m_{sft}$ is the observed catalog magnitude.
- $p_{sft}$ is the modeled magnitude change.
- $\sigma_{sft}$ is the catalog magnitude uncertainty in the original fits.
- $U_{sf}$ is the set of usable observations for that star/filter.

In words, the calculation subtracts the predicted change from each observed magnitude and takes the inverse-variance-weighted mean.

There is **one constant brightness level across all usable visits**, not a separate constant per visit or roll group.

The predicted magnitude for an individual observation is therefore

$$
\boxed{
\widehat m_{sft}
=
M_{sf}+p_{sft}
}
$$

This allows stars observed only after the roll to constrain the optical evolution within the post-roll interval, even without an EP3 measurement.

### Calculate the likelihood

Each usable measurement contributes its individual residual to

$$
\boxed{
\chi_{\rm data}^{2}
=
\sum_{s,f}
\sum_{t\in U_{sf}}
\left[
\frac{
m_{sft}-M_{sf}-p_{sft}
}{
\sigma_{sft}
}
\right]^2
}
$$

The original fits use fixed catalog magnitude uncertainties, so maximizing the Gaussian likelihood is equivalent to minimizing this weighted sum of squared residuals.

The implementation performs the arithmetic in logarithmic flux:

$$
\ln F=-0.4\ln(10)\,m,
$$

$$
\sigma_{\ln F}
=
0.4\ln(10)\,\sigma_m.
$$

This produces the same normalized residuals as the magnitude-space equations.

**Importantly, the likelihood uses individual observed magnitudes.** It does not fit detector medians, percentile ranges, or observed magnitude differences relative to a first visit.


### Optimize the model

The optimizer changes:

- The detector-wide reflection-amplitude coefficients $a_j$.
- The detector-wide reflection-phase coefficients $\phi_j$.
- The post-roll magnitude offset for each filter.

At every trial, it recalculates the wavelength-dependent response, predicted signals, magnitude changes, profiled stellar brightness levels, and individual measurement residuals.

For the original fits, the objective is

$$
\boxed{
\mathcal L
=
\chi_{\rm data}^{2}
+
\mathcal R_{\rm amplitude}
+
\mathcal R_{\rm phase}
}
$$

The regularization discourages unnecessary departures from unit-amplitude modulation and strongly varying phase coefficients.

The original regularization weights are:

- **Amplitude:** 1000
- **Phase:** 100

The ice histories, tile optical states, stellar SEDs, and reference effective-area curves remain fixed throughout optimization.

### Roll-offset identifiability

The post-roll offsets are identifiable only when fitted stars connect the pre-roll and post-roll groups.

No such fit-used stars were found for **WFI07–09 and WFI16–18**. Their saved roll offsets should therefore not be interpreted as independently measured calibration shifts.

## 7. Apply the Photometric Corrections

For the latest comparison plots, I first subtract the saved roll offset from each observed magnitude:

$$
m_{\rm adjusted}(t)
=
m_{\rm observed}(t)
-
Z_{\rm roll}(t).
$$

I then subtract the predicted ice-induced magnitude change relative to the plot's reference visit:

$$
\Delta m_{\rm corrected}(t,t_0)
=
\Delta m_{\rm adjusted}(t,t_0)
-
\Delta m_{\rm ice}(t,t_0),
$$

where

$$
\Delta m_{\rm ice}(t,t_0)
=
-2.5\log_{10}
\left[
\frac{I(t)}{I(t_0)}
\right].
$$

The three displayed cases are:

1. **No ice correction:** Roll-adjusted observations, without an optical correction.
2. **Unmodulated ice correction:** Original clean reflection, with the fixed ice history.
3. **Modulated ice correction:** Fitted clean reflection, with the same ice history.

The same saved roll offsets are used in all three cases.

The reference visit generally has nonzero ice thickness, so the correction represents the modeled change between two actual optical states, rather than necessarily between a clean and an iced detector.

## 8. Construct the Cumulative Comparison Plots

The latest cumulative comparison uses only star/filter pairs with a quality-valid **EP3-pass-1 measurement**.

Every subsequent observation is compared with that star's own EP3-pass-1 magnitude.

This is distinct from the numerical reference used during fitting: **the fit does not require an observed EP3-pass-1 magnitude, but the cumulative plots do.**

For each detector/filter/visit, I plot:

- The median individual-star relative flux change.
- The 16th–84th percentile range across those stars.

The magnitude differences are converted to percentage flux changes using

$$
\boxed{
\Delta F_{\%}
=
100\left(10^{-0.4\Delta m}-1\right)
}
$$

These plotted statistics are calculated after fitting. They are not inputs to the likelihood or the optimization.
