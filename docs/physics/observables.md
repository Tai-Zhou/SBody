# Flux and magnification

(obs-03)=
## From a traced ray to flux

The Doppler factor is $g=\nu_\mathrm{obs}/\nu_\mathrm{src}=1/(1+z)$.
{cpp:func}`sbody::View::trace` stores $g$ in `record[2]`. The command-line
program writes its reciprocal in column 15 of the
[orbit output](../getting_started.md).

{cpp:func}`sbody::View::magnification` compares a cone at the emitter
with its image at the observer. Denote the two solid angles by
$\Omega_\mathrm{src}$ and $\Omega_\mathrm{obs}$. The factor passed as
`magnification` to the flux functions is

$$
\mathcal{M} = g\,\frac{\Omega_\mathrm{src}}{\Omega_\mathrm{obs}}.
$$

The solid-angle ratio already includes the $g^2$ beaming factor. Applying
an additional $g^3$ to $\mathcal{M}$ would count the frequency shift and
beaming twice.

| Quantity | Routine | Inputs combined by the routine |
| --- | --- | --- |
| Bolometric flux | {cpp:func}`sbody::flux` | $F_\mathrm{obs}=L_\mathrm{src}\,\mathcal{M}\,g$ |
| Flux density | {cpp:func}`sbody::fluxDensity` | $F_{\nu,\mathrm{obs}}=L_\nu(\nu_\mathrm{obs}/g)\,\mathcal{M}$ |

The extra factor of $g$ in bolometric flux comes from integrating over
observed frequency, with $d\nu_\mathrm{obs}=g\,d\nu_\mathrm{src}$.

(obs-04)=
## Power-law hotspot spectrum

For $L_\nu\propto\nu^{-\alpha}$, the emitted frequency corresponding
to a fixed observing frequency is $\nu_\mathrm{obs}/g$. Thus

$$
L_\nu(\nu_\mathrm{obs}/g)=g^\alpha L_\nu(\nu_\mathrm{obs}).
$$

{cpp:func}`sbody::Hotspot::spectralDensity` applies this shift to the
source luminosity at the emission proper time. Pass its result directly
to {cpp:func}`sbody::fluxDensity` with the ray magnification.
