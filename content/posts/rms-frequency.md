+++
title = 'Where Is Frequency Hidden in RMS Simulations?'
date = 2026-11-27
draft = false
+++

## Introduction

While working with a positive-sequence dynamic RMS power system simulator, the following question arose: how can accurate frequency measurements be obtained during a user-initiated discrete event such as a step change in generator loading? Using generator speed for this purpose is insufficient because it depends on generator inertia and governor controls that are quite slow compared to the event speed. In positive-sequence RMS simulations, voltage and current are represented by slowly varying phasors (RMS magnitude and angle) rather than instantaneous waveforms. Since the carrier frequency is removed from the mathematical representation, frequency is not always available as an explicit signal. So, where to take frequency measurements from? 

To answer this question, time-domain simulations in PSCAD were used as a reference. PSCAD is not an RMS simulator, but it can serve as a reference because it preserves instantaneous electrical quantities from which frequency can be measured directly and it becomes possible to observe "true" (close to actual) frequency deviations. Keeping this as a reference, we are going to try an approach to get the same measurements using only information contained in phasors.

## Test system 

The test system in PSCAD is shown in the figure below and it includes the following parts:
 - A synchronous generator supplying a resistive load that is step-wise increased (from 0.4 pu to 0.8 pu).
 - Field voltage and mechanical torque are regulated via PI controllers keeping generator speed and terminal voltage at 1 pu. 
 - Terminal voltage and current phasors are extracted from instantaneous signals using FFT (Fast Fourier Transform) blocks.
 
Generator speed and measured frequency are recorded as simulation outputs. Frequency measurements are taken from the PSCAD built-in block. A frequency-tracking loop based on the voltage phasor is also added for comparison and described in the next section.

![Test system](/images/rms-frequency/system.jpg)  
*Figure 1: Full test system in PSCAD.*

## Phasor-based frequency tracking

Intuitively, if the actual system frequency becomes higher than the nominal frequency, the voltage phasor rotates slightly faster than expected and its angle continuously increases. Likewise, when the frequency decreases, the angle drifts in the opposite direction. Therefore, the rate of change of the phasor angle directly reflects frequency deviation from the nominal value. Therefore, the phasor-based frequency-tracking method is based on the rate of change of the phasor angle and can be calculated as:

$$
f=f_0+\frac{1}{2\pi}\frac{d\Theta}{dt}
$$

where $f$ is the actual frequency, $f_0$ is the base frequency (50 Hz in these simulations) and $\Theta$ is the voltage phasor angle. 

Direct differentiation of the phasor angle is highly sensitive to numerical noise, making filtering necessary for practical implementations. Therefore, in the test system, to remove numerical oscillations caused by rapid changes in the angle and its derivative, two filters are used - filtered derivative and low-pass filter. Trigonometric functions have been added to exclude phase jumps when the angle wraps from $-\pi$ and $+\pi$. 

**Important note:** In order to mimic RMS simulator behavior where frequency tracking is not used, the FFT block has this setting disabled. 

![FFT](/images/rms-frequency/fft.jpg)  
*Figure 2: FFT block settings window in PSCAD.*

Although the FFT operates with frequency tracking disabled, its output angle still reflects the phase displacement that accumulates when the actual system frequency deviates from the nominal frequency. The derivative of this angle therefore contains information about frequency deviation.

## Test results

The figure below shows a comparison of generator speed (blue), measured frequency by built-in PSCAD block (green) and by the described phasor-based approach (red). Conclusions that can be made: 
 - Generator speed is not an adequate signal to assess fast frequency changes in the system and especially when the frequency nadir must be identified. 
 - Phasor-based approach provides a reasonably accurate representation of the actual frequency change in the system: the frequency nadir is close to the reference (the green curve).
 - The remaining discrepancy in dynamics is primarily caused by the filtering required to suppress numerical noise in the derivative calculation, which introduces a small delay and attenuates fast transients. 

![frequency](/images/rms-frequency/f.jpg)  
*Figure 3: Frequency signals during simulations of the load step change.*

The observations are based on a simple generator-load system and could be validated further for weak grids, converter-dominated systems, and large disturbances.

## Actual use case in RMS simulations

The test presented above uses angle extraction from the instantaneous voltage. Therefore, it is also of interest to evaluate the approach for RMS-only simulations (without time-domain waveforms). The figure below demonstrates such a comparison: 
 - The reference simulation (the blue curve) is performed in DIgSILENT PowerFactory for a similar discrete event as above - the load supplied by the generator is increased twice.
 - The above-mentioned positive-sequence dynamic RMS power system simulator outputs the generator terminal voltage angle. It is post-processed (the red curve) for two cases:
     - the left plot: the frequency is calculated by applying a filtered derivative to the angle signal with a time constant of 20 ms (simulation time step is 10 ms). 
     - the right plot: the frequency is calculated in the same way, but a rate-of-change-of-frequency (ROCOF) limit of 1 Hz/s is additionally applied and the new sample $f_k$ is calculated from the previous $f_{k-1}$ as $f_k=f_{k-1}\pm0.01\cdot\text{min}(1,|r_f|)$, where $r_f$ is the ROCOF, obtained by applying an additional filtered derivative with a time constant of 50 ms to the frequency signal. 
 
![frms](/images/rms-frequency/frms.jpg)  
*Figure 4: Comparison of simulated and phasor-based post-processed frequency signals.*

As can be seen, limiting the ROCOF improves the estimation of the frequency nadir, yet filtering leads to a delayed response. For reference, the figure below shows the angle deviation during the event. A noticeable jump occurs at 1 s, causing the spike in the derived frequency; therefore, filtering is applied.

![angle](/images/rms-frequency/angle.jpg)  
*Figure 5: Simulated voltage phasor angle.*

## Conclusion

The short answer to the question posed in the title is: it is in phasor angle.

<div align="right">
_____________________________________________

<em>All models are wrong, but some are useful.</em>
</div>

