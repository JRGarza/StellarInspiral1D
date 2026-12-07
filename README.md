# StellarInspiral1D

This is an extension for MESA to simulate an in-spiraling object in a star, initially described in [Fragos et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019ApJ...883L..45F/abstract). Hence, you need to have an installed version of MESA (we recommend using the MESA release r23.05.1). If you would like to reproduce the results from [Roman Garza et al. (2026a)](https://ui.adsabs.harvard.edu/abs/2026A%26A...707A.163R/abstract) for merger simulations involving extremely massive stars (EMS), you would require a [patched MESA release](https://github.com/JRGarza/mesa/tree/r23.05.1-kap_extrapolation_lowR).

Its main application is meant for simulating a common envelope phase where the envelope of one star engulfs its companion. This companion can be any kind of object, while for the in-spiral it will be treated as a simple object.

In its current version, there are three steps:

1. [Pre-evolution](#step-1-pre-evolution)
2. [Relaxation](#step-2-relaxation)
3. [In-spiral](#step-3-in-spiral)

Those steps are meant to be run consecutively. There are shell scripts that do this:

* rn_HMS-CO.sh
* rn_HMS-HMS.sh
* rn_HMS-single.sh

They differ only by using a different first step.

To run a full simulation, you simply run one of those scripts, e.g. run `./rn_HMS-CO.sh` in a shell/terminal opened in the main directory of this extension.

Those will move to the different subdirectories and call the scripts in there. Each subdirectory for steps contains the common MESA scripts `clean`, `mk`, `rn`, `re`, and a make directory with the `makefile`. The makefiles are adapted to compile the needed code for each step. Besides this, there is another script in each step subdirectory, `cpy`, which takes care of moving the final models to a common place, see the [models section](#models). The files starting with the keyword `inlist` are described in the [inlists section](#inlists).

## Step 1: Pre-evolution

Currently, there are four options for the evolution until the onset of the engulfment. Those are based on the framework used in POSYDON. Each case has its own subdirectory starting with the keyword `step1_`.

### HMS-CO

This starts with a zero-age main-sequence hydrogen-rich star and a compact object as a companion. The companion is treated as a point mass in a binary with the stellar component. Hence, it uses the binary module of MESA to generate the stellar model at the onset of the engulfment.

### HMS-HMS

This starts with two zero-age main-sequence hydrogen-rich stars in a binary. Here, both components are simulated as stars until a condition for an unstable engulfment of both stellar components is reached.

### HMS-single

This starts with a single zero-age main-sequence hydrogen-rich star and evolves it as a single star. This is aimed at use cases where the in-spiraling component has a negligible effect on the stellar evolution until the engulfment.

### build-EMS

This starts with a single zero-age main-sequence hydrogen-rich star and evolves it as a single star of 0.7 solar masses that grows in mass through cold gas accretion. This is aimed at use cases where the donor is an EMS with 1000 solar masses. Use this case to reproduce the results by [Roman Garza et al. (2026a)](https://ui.adsabs.harvard.edu/abs/2026A%26A...707A.163R/abstract).

### Other cases

If there are other use cases where a different progenitor evolution is needed, a new step 1 can be introduced.

## Step 2: Relaxation

This step is aimed to make a smooth transition to the in-spiraling phase. It places the in-spiraling object into the star and allows the stellar profile to adjust. So it evolves the star a bit, while keeping the new object at a given position.

This phase acts in the subdirectory `step2_RelaxModel` and uses only the star module of MESA together with the in-spiral extension.

### Step 2.1: EMS hydro

This step is aimed to make a smooth transition to the in-spiraling phase, particularly for the case where the donor is an EMS. In this step, accretion is halted and the Newton hydrodynamic solver, without artificial viscosity, is used instead of the hydrostatic one.

### Step 2.2: EMS hydro

This step is aimed to make the transition to the HLLC hydrodynamic solver in MESA. Additionally, flux-limited radiation transport is enabled to improve the treatment of radiative losses and to allow the boundary condition to be set by reducing the outer optical depth to one tenth of its previous value.

## Step 3: In-spiral

Here we enable the drag to act on the in-spiraling object. This drag changes the orbit of the in-spiraling object, injects energy into the stellar envelope, and imparts a torque.

This phase acts in the subdirectory `step3_inspiral` and uses only the star module of MESA together with the in-spiral extension.

### Step 3: In-spiral EMS

Here we enable the drag to act on the in-spiraling object for the case where the donor is an EMS. This drag changes the orbit of the in-spiraling object, injects energy into the stellar envelope, and imparts a torque. This particular case leads to a merger; the evolution is continued past that point.


## models

There is a subdirectory `models`. It stores the models needed at the beginning of each step. Hence, it initially contains a ZAMS file only. When running, the final model of each step gets copied here to serve as the input for the next step. An already existing model is saved by appending `.old` to its name. Hence, there is a saved copy of the last run (only).

## inlists

There is a subdirectory `inlists`. It contains the common inlists:

* `inlist_star_common`: this is the common inlist loaded for all star modules. It contains all the parameters that get (potentially) changed from the MESA defaults. It also contains all the stuff that might get changed for individual steps only. This should serve as an overview; hence, it shows the set value, a short description, a statement of what the MESA default is, and a comment on why it got changed.
* `inlist_binary_common`: this is similar to the previous one, but for the binary module of MESA.
* `inlist_x_ctrls_POSYDON`: this is a shared inlist for all the extra values needed for the steps which are based on POSYDON modifications in the `run_binary_extras` or `run_star_extras`, see the [common_code section](#posydon).
* `inlist_x_ctrls_CE`: this is a shared inlist for the common envelope part, used for the common envelope simulations like the one from [Fragos et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019ApJ...883L..45F/abstract). It contains the extra values needed for this code part, see the [common_code section](#inspiral).
* `inlist_x_ctrls_CE_EMS`: this is a shared inlist for the common envelope part, used for merger simulations involving EMSs like the ones from [Roman Garza et al. (2026a)](https://ui.adsabs.harvard.edu/abs/2026A%26A...707A.163R/abstract). It contains the extra values needed for this code part, see the [common_code section](#inspiral).
* `history_columns_common.list`: this is a shared list for columns written to the star's history files.
* `profile_columns_common.list`: this is a shared list for columns written to the star's profile files.

Each step contains the main inlist(s) that take care of stacking the inlists; these are called `inlist` (and `inlist1`, `inlist2`). Additionally, there are inlists specific to each step and MESA module, which are therefore called `inlist_#module_step?` (`#module` is `binary` or `star`; `?` is `1`, `2`, or `3`). Here you can find the step-specific changes. In case there is more than one star, there are last-level inlists `inlist_star?` (`?` is `1`, `2`) which only do the naming of files and directories to differentiate the two stars.

## common_code

There is a subdirectory `common_code`. It contains different bunches of code and data.

### inspiral

In this subdirectory is the code needed for the in-spiraling steps:

* `CE_run_star_extras`: this file contains the common functions usually in the `run_star_extras`, which are common for all the in-spiraling steps
* `CE_adjust_mdot`: this file contains the function to have a smoother mass loss
* `CE_after_struct_burn_mix`: this file contains the functions to remove unbound material and recalculate the recombination
* `CE_before_struct_burn_mix`: this file contains the function to recalculate the recombination
* `CE_energy`: this file contains the functions how much and where energy is injected in the star
* `CE_orbit`: this file contains the functions to deal with the orbit the in-spiraling object is on
* `CE_timestep`: this file contains the functions to put additional constraints on the calculation of the next time step
* `CE_torque`: this file contains the function for getting the torque the in-spiraling object causes

### POSYDON

* `POSYDON_run_star_extras`: this file contains the common functions usually in the `run_star_extras`, which are common for all the steps based on POSYDON
* `POSYDON_run_binary_extras`: this file contains the common functions usually in the `run_binary_extras`, which are common for all the steps based on POSYDON

### ionization

This is the required code from the ionization branch of MESA (https://github.com/MESAHub/mesa/tree/rf/ion) which is not part of MESA revision r23.05.1 but is needed for this extension.

### ionization_data

This is the data needed for the ionization code. It is copied from MESA revision r9793, which contained the ionization code and this data set in `${MESA_DIR}/data`.

## Citing this work

If you use this code in your research, please cite the following papers: [Fragos et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019ApJ...883L..45F/exportcitation) and [Roman Garza et al. (2026a)](https://ui.adsabs.harvard.edu/abs/2026A%26A...707A.163R/abstract).

