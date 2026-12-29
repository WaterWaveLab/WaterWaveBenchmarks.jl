// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= How do I put my solver in the table? <visitor>

A visitor receives a fresh wave and a setting. It returns the final coefficients in the order of @fft. The example below works with one complex field and diagonal linear rates. It evaluates the same padded nonlinear term as the other method. Calls count automatically. Return each field with the element type of its initial coefficients. A mismatch fails the trial, and so does an exception of the visitor. The table keeps its first line and the comparison goes on.

#example("visitor")

To derive the step, write $u'=L u+N(u,t)$ and over a single step put $v(s)=e^(-s L) u(t+s)$, the integrating-factor transformation of #cite(<Lawson1967>,supplement:[pp. 372--374]). Then $v'=e^(-s L) N(e^(s L) v,t+s)$. Predict the midpoint of $v$ with its initial derivative and integrate with the derivative there. Multiplying back by $e^(h L)$ gives the two lines containing `half`. On a fixed finite grid for smooth data the midpoint prediction has error $O(h^2)$, so its contribution after multiplication by $h$ is $O(h^3)$, the same order as the quadrature error by Taylor expansion. This argument gives no uniform estimate as the grid changes.

Request the visitor by a distinct label and give its settings in order. The other solver takes the same settings, here step counts imposed by #name("equal_steps"). Inspect `p` for the price and `t` for the trials. For unrelated settings make separate calls with the same `target`, use distinct labels and join the tables vertically. Keep automatic and hand-chosen prices distinguishable. A hand-tuned list has no automatic confirmation requirement.

A price row ends with `smallest_error`, the smallest error that the solver reached in any finished run. A slow solver and a wrong one can both leave the price blank. A smallest error near one points to a wrong solver, most often one whose coefficients were never divided by the number of points. If there are successful runs and none comes closer than one half the library warns.

== What if my solver works with samples? <samples>

Program 27 of #cite(<Trefethen2000>,supplement:[pp. 111–112]) sends two solitary waves of the Korteweg–de Vries equation through each other. It takes the dispersion into an integrating factor and advances the rest with the classical method of order four. The visitor below does the same for the wave `overtaking`.

#example("samples")

Three things differ from the previous example. Every wave stores complex Fourier coefficients, a real one too, whose coefficients satisfy $hat(u)_(-j)=overline(hat(u)_j)$. The line of `mine` that computes `u` and its last line therefore pass from coefficients to samples and back. Next, the program evaluates a product of its own, so it adds one to `w.evaluations[]` each time.

Last, the target. The default is an accurate integration of the library's equations on the same grid, and it judges the steps in time alone. A program with other derivatives, or without the additional points of @padding, solves slightly different equations and can have a remaining discrepancy even as the step tends to zero. Time and space errors can also cancel at a finite step. The function #name("exact_solution") gives the wave itself. Against it space and time are judged together.

All three solvers have a price here, and they lie close to each other. Change the wave to `:cnoidal`. The exponential method then needs less than half the calls of the visitor and about a tenth of those of `LawsonDP54()`. That train keeps its shape, while an integrating factor turns each of its harmonics separately and must follow the fastest turn, as @worst explains.

== What if I supply the equation too? <new>

First choose a case for which the sign, scale and units can be checked independently. Take $ψ=a exp(i(k x-ω t))$ in the cubic equation of @model-schrodinger (@Zakharov1968). Substitution gives $ω=k^2/2-a^2$. For $a=1\/2$ and $k=2$, action and momentum per unit length are $a^2$ and $k a^2$. A wrong sign can preserve both. This makes a useful control before attempting a many-mode packet.

#example("add")

The force of this program knows nothing of counting. The constructor #name("BenchmarkWave") counts each call for it. The exact wave enters as a function of one point and the time, the conserved quantities as a function of the state. Without the first, the errors refer to the reference of @recipe alone. Without the second, no integral is reported. A single complex mode needs no extra points here, because its modulus is constant. For many modes evaluate the product on a finer zero-padded grid (#cite(<Canuto2006>,supplement:[§3.4.2, pp. 134--135])), as in @padding. Record the scale of each invariant. The water waves of the library report volume and energy for a whole period per unit width, while the action of this carrier is a spatial mean.

The object can go straight to #name("compare"). For a permanent addition place a function beside the others in `src/waves.jl`, pass the number type and an optional odd point count, register the name in `WAVES` and update the help and tests. To rank a new problem, specify its family and eligible methods in `comparisons/methods.jl`. The schedule in `time_steppers.jl` then includes it. Recompute the scores of all competitors on the new collection. Leave single tones outside that collection.

Check the profile by substitution away from the initial time. Test projection against a direct convolution, refine the box or grid separately and justify the reference. For a new stiff equation the automatic choice in @recipe may be unsuitable. In that case compute and check a target separately and supply it explicitly.

== Which mistakes can the comparison catch? <inputs>

*Before the run.* Supply one or two directions, at least two points in each, with matching wavenumber lengths and a full array per field. A real transform that keeps only $floor(n/2)+1$ entries in the first direction loses the layout of @fft. It is refused when $n>2$. In two dimensions divide the forward transform by the product of both lengths. The constructor copies the state. The common floating type of the real parts of its entries sets the precision of the axes and duration. Supply a finite positive duration representable in that type. The sign and finiteness checks precede conversion, so verify the converted duration too. Neither the order of the modes nor the scale of a transform follows from its dimensions.

*Real or complex?* If in doubt pass `parameters=(; envelope=true)` for a complex envelope or `parameters=(; envelope=false)` for a real field. Otherwise a profile returning a complex number anywhere on the grid at either endpoint in time identifies an envelope, even when its imaginary part vanishes. With no profile, inspect the unscaled inverse transform $v$ of each field. Evidence of a complex field means
$ max abs("Im" v)>100 ε_"mach" max(1,max abs(v)). $
One such field suffices. Without evidence the choice stays open. On reconstruction repeat the test on the state supplied and ask for a choice if still ambiguous. A small imaginary part can be rounding or a real signal in a small field.

*After the run.* The profile and the returned state must give the expected number of fields with the right axes and finite numerical entries. A visitor must also preserve the element type of each field. The comparison takes a copy of a supplied target. Each visitor invocation starts from a new copy of the wave. The built-in methods reuse a working wave per method and restart from a copy of its initial state. A changed grid, wavenumber vector, initial field or linear coefficient detected on return invalidates the trial. A counter under a finite budget must never decrease. The call that would exceed the limit sets a flag and is refused before the force is evaluated.

A failed trial has infinite error. A visitor exception before return gives a warning once per solver unless the budget ran out. Interrupts propagate. An invalid result, a nonfinite distance or inconsistent repeats can fail a trial even if the solver returned normally. A further warning recalls how the coefficients are scaled when there is at least one successful finite trial and every such error is at least one half. These safeguards cannot detect a visitor that silently uses a different equation.

*What identifies a target?* The label is computed from the full Julia representation of the equation, the duration, the grid, the wavenumbers, the initial state and the target, in this order. The letter `r` precedes its sixteen hexadecimal digits. Record the floating type and bit precision separately and keep the parameter representation. Use labels within one Julia version.

*What survives rounding?* Join tables only with identical headings in identical order. The plain and Markdown views use three significant digits for floating values except for whole numbers of modulus below a million. A dash marks a missing value. The comma-separated rows retain number strings and leave missing entries empty. Quoting protects commas, quotes and newlines within a value. Use the unrounded rows for @price.

= How do I repeat the experiment? <repeat>

Use a disposable copy of the matching WaterWaveBenchmarks release. Save the original results. From the library root run this command once per Julia version in a fresh comparisons environment.

```sh
julia --project=comparisons -e '
    using Pkg
    Pkg.Registry.add("General")
    Pkg.Registry.add(Pkg.RegistrySpec(
        url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
    Pkg.add(["WaterWaveBenchmarks", "WaveTimeSteppers",
             "WaterWaveTestSuite", "FFTW"])'
```

To repeat the residual and third integration checks in @probes see the two programs in `docs/checks`. For the printed Julia programs start `julia --project=comparisons`. Use a fresh process for each. The comparison files use double precision. Keep the Julia version, dependency versions, hardware and thread counts with new measurements. Even a small difference in rounding can change a rejected step.

*Read the archive.* The first command below recomputes the reports and the comparison plot from the CSV files without advancing a wave. With `TOOL` set to the absolute path of WaterWaveDocs, `make docs` regenerates the tables and drawings and builds both editions. The last command checks links and shared material.

```sh
julia --project=comparisons comparisons/summary.jl
make docs
make check
```

*Measure again.* The following command repeats the sweeps, the extra grids and the isolated timings with two processes. It writes into a new folder under `comparisons/runs`, touches none of the saved tables, and ends by printing how far the new errors and counts agree with them.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 15 julia --threads=1 --project=comparisons \
    comparisons/time_steppers.jl --processes=2
```

A strict repetition compares errors and counts exactly on the same machine and versions. Elsewhere the last digits of the arithmetic may change a few rejected steps. Add `--out=FOLDER` for another folder. Only `--replace` overwrites the saved tables and rebuilds the reports. The long train of @long has a program of its own, `comparisons/long_train.jl`, which replaces its file and starts nine processes.

*Check one row.* Start with `comparisons/results/time_steppers_soliton.csv` and @read. Match the grid, precision, parameters and reference before selecting a method. The reference label is a fingerprint of the equation, duration, grid, modes, initial state and target. A label helps detect mixed rows within a version. Save the states too. A label cannot prove identical evolution code.

Repeat the scan in @last and the arithmetic in @price. Recover the denominators before removing any wave. Apply @means to the unrounded ratios. For the decision rule also read `long_train.csv`. The web page on reproduction gives the commands for just one wave, including the sensitivity of `Relaxation` (@Ketcheson2019; @Ranocha2020) to floating-point rounding across Julia versions. A comparison is complete when another reader can tell what was held fixed, what was measured and where the evidence runs out, matching the reproducibility standard of @Roache1997.
