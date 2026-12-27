# Boost converter simulation · When a load step reverses

The EVENT correction reduces voltage error when a heavier load stays connected. When the load returns to its initial value after **100 µs**, EVENT accumulates **2.26×** the absolute voltage error of FAST over 40 ms. Two conditions independently block a second correction at the first sample reflecting the return. The 2 ms lockout is still active, and the previous absolute voltage error is 186 mV, well above the detector's 1 mV quiet threshold. Removing only the lockout leaves the entire simulated output trace unchanged. Ordinary feedback keeps running.

![Simulated voltage error for a sustained load step and a 100 microsecond pulse](comparison.svg)

## Run the comparison

Use CPython 3.12 with assertions enabled. Only the standard library is required. From this directory choose a new output directory for each benchmark run.

~~~sh
python -ISB demo.py
python -ISB run.py ../boost-results --full
~~~

The [demo](demo.py) resimulates four PWM traces and checks the figure. [The benchmark](run.py) writes corners, metrics, margins and stress CSVs. Omit `--full` to skip reselection of the historical 64 PI and 256 PID candidates. Expect **LOCK STOP** for the historical controller followed by **EVENT MET** for the new tests. The historical failure is required. A nonzero exit indicates a failed check or run. Strict equality of the frozen grid results was tested on Windows x64 with CPython 3.12.16. Floating-point and math-library differences may affect exact comparisons.

## What changed

[The model](model.py) uses a 5 V input, 9 V target, 12 Ω nominal load, 100 µH inductor with 120 mΩ series resistance and 220 µF capacitor. It samples at 100 kHz and applies commands one cycle later with duty limited to 0.05–0.85. Each step changes either the input by ±9% or the load resistance from 12 Ω to 8.4 or 16.8 Ω. Every controller gets input voltage, output voltage, the same nominal static feedforward and the same equilibrium initialization. An averaged model and an ideal centered PWM model run separately.

- **PI and PIDf** use the [historical gains](Boost.json). **PULSE** adds one nominal current and volt-second correction on a line change. At corner B (115 µH, 176 µF, 90 mΩ) and 8.4 Ω, PIDf and PULSE miss the 45° phase requirement at **41.844°**.
- **FAST** keeps PULSE and changes derivative memory from 0.65 to 0.35. This alone raises local phase margin to **48.069°** at B. It also serves as a stronger baseline for testing the event logic.
- **[EVENT](event.py)** keeps FAST feedback, spreads line compensation over three commands and estimates a load change from the initial voltage slope. It briefly adjusts duty and shifts the integrator. These corrections are inactive near equilibrium. The B margin is shared with FAST. A separate numerical PWM linearization gives 48.071°.

## Results and costs

Each cell sums absolute voltage error over 40 ms per step in V·ms, sampled at PWM cycle boundaries. Lower is better. The known regressions use two component corners. The new holdout uses four separately drawn corners with the same steps, so compare methods within each row. [Protocol and exact gates](PROTOCOL.md) include both models and the additional comparisons against FAST. The new corners were held out from design, without independent human blinding.

| PWM group | PI | PIDf | PULSE | FAST | EVENT |
|---|---:|---:|---:|---:|---:|
| Known · 4 line steps | 0.60276 | 0.11586 | 0.03490 | 0.03389 | 0.03275 |
| Known · 4 load steps | 1.99428 | 0.30184 | 0.30184 | 0.30581 | 0.18710 |
| New · 8 line steps | 0.97672 | 0.23061 | 0.04114 | 0.03956 | 0.03193 |
| New · 8 load steps | 3.27073 | 0.59218 | 0.59218 | 0.59506 | 0.28312 |

Both models pass the new finite tests. Minimum averaged phase/gain margins are 48.069° / 8.283 dB on A/B and 52.129° / 8.977 dB on the new cases. [Cross-checks](check.py) use RK4 perturbations, a direct frequency sweep with crossing refinement and local closed-loop stability checks. These are local estimates. A finite scan can miss close crossings.

**Trade-offs.** On the sustained B load step, EVENT reduces peak deviation from 217.8 to 186.2 mV versus FAST, but peak sampled/edge inductor current rises from 2.281 to 2.484 A and duty total variation from 0.131 to 0.360. On the known line steps the worst EVENT peak is 28.54 mV versus 24.79 mV for FAST. EVENT also loses to FAST on line IAE at A and H0. The command variation counts the transition from the final preconditioning command. Applied duty is checked separately against the delay queue.

**Load reversal.** At corner B, a 100 µs heavy-load pulse gives 0.09993 V·ms with EVENT versus 0.04419 with FAST. A separate one-cycle pulse (10 µs) gives 0.07067 versus 0.00449 V·ms (**15.74×**). For that shorter pulse the measured error change on return is also too small to trigger detection. Reproduce this extra diagnostic from the repository root with `python -B -c "from run import test; print([test('B', m, 'PWM', 'pulse', 1., .7, restore=1)['iae'] for m in ('EVENT', 'FAST')])"`.

**Other failure cases.** Alternating input measurement error of ±0.7% triggers 3,999 line events in 4,000 cycles, compared with none at ±0.5%. Dropping the input to 35% of nominal (5 V to 1.75 V) for 100 cycles clips duty for all 100 cycles. A 100× load resistance and a 32-cycle delay leave continuous conduction, the latter during preconditioning. Subsequent values are diagnostic only. No startup, protection, quantization, semiconductor losses, discontinuous-mode operation or hardware tests are covered.

## Prior work and scope

[Microchip's voltage-mode example](https://github.com/microchip-pic-avr-examples/4swbbevb-power-voltage-mode-control) covers digital compensation and loop margins. [CL_Boost](https://github.com/rohanlalwani/CL_Boost) demonstrates discrete PI. [TI SLVA061](https://www.ti.com/lit/an/slva061/slva061.pdf) discusses the boost power stage. This experiment compares event logic with the same delayed feedback, exposes the reversal and accounts for both command and applied duty. It makes no novelty claim. No third-party source, data or hardware measurements are bundled.

AI generated the code, simulations, tests, figure and documentation. The project owner has yet to reproduce the results independently. No project license has been selected.
