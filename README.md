# BabaYaga@NLO

`BabaYaga@NLO` is an event generator for Bhabha scattering, $\mu^+\mu^-$, $\pi^+\pi^-$, photon pair production and
radiative channels $\mu^+\mu^-\gamma$, $\pi^+\pi^-\gamma$ and $e^+e^-\gamma$ at flavour factories currently developed by
C.M. Carloni Calame, M. Ghilardi, A. Gurgone, G. Montagna, M. Moretti, O. Nicrosini, F. Piccinini and F.P. Ucci. [(*)](#footnote)

## Compiling and running the code

Customize the `Makefile` according to your system environment, then run:

```bash
make
```

By default, compilation is performed using `main.F` to produce the `babayaga` executable.

### Verifying the Installation

To verify that the installation was successful, run:

```bash
./test_channels.sh
```

The test may take a few minutes to complete. If the setup is correct, the terminal will display:
`CHECK OK, CORRECT INSTALLATION`

### Compiling the embedded version

A template main driver (`driver_gen_events.F`) is provided as a minimal example of calling the event generator as a routine.

To compile the embedded version, run:

```bash
make libbabayagafull.a
gfortran -O3 -fPIC driver_gen_events.F libbabayagafull.a -o babayaga-routine
```

## External programs

In $\textrm{BabaYaga@NLO}$, we make use of the following external programs:

- [`RECOLA`](https://recola.gitlab.io/)
- [`COLLIER`](https://collier.hepforge.org/)
- [`LoopTools`](https://feynarts.de/looptools/)
- [`RANLUX`](https://luscher.web.cern.ch/luscher/ranlux/) (C version)

## Hadronic Vacuum Polarization choice

The hadronic contribution to the vacuum polarization can be calculated by means of three different routines:
1.  `NSK` (default), [Novosibirsk parameterization](http://cmd.inp.nsk.su/~ignatov/vpl/) by Fedor Ignatov
2. `HADR5N16`, [routine](http://www-com.physik.hu-berlin.de/~fjeger/) by F. Jegerlehner 
3. `HMNT`, routine by K. Hagiwara, A.D. Martin, D. Nomura and T. Teubner
   
You can choose it in the interactive menu. Please notice that the `HADR5N16` and `HMNT`routines are legacy implementations and not reliable close to narrow resonances, where the only reliable is `NSK`. If needed, `HADR5N16` and `HMNT` could be replaced with newer versions upon request to the authors.

## Radiative channels

In the case of radiative channels $\mu^+\mu^-\gamma$ and $\pi^+\pi^-\gamma$ you can choose
between gauge-invariant subset of corrections:
- ISR corrections (Pure ISR at tree level and NLO-ISR corrections)
- FSR corrections (Pure FSR at tree level and NLO-FSR corrections)
- FULL corrections

This can be done by tuning the parameter `ifisrfsr` in the file `userinterface.F` with 
the following convention:
- `10` &rarr; ISR
- `01` &rarr; FSR
- `11` &rarr; FULL

Please notice that to change the subset to be considered, you have to run `make` again.
In the case of radiative Bhabha scattering $e^+e^-\to e^+e^-\gamma$ (`fs er`) the full set of
diagrams (all $s$- and $t$-channel contributions) is always included. The event selection on the
charged leptons is controlled by the parameter `chtag` (double, single or no tagging), which
allows the description of configurations where one or both leptons are lost in the beam pipe.

## Hadronic channels

In the case of the $\pi^+\pi^-$ channel, the form factor is introduced within three
different approaches:
- F x sQED
- GVMD
- FsQED

In the case of the  $\pi^+\pi^-\gamma$ channel, the form factor is introduced within the factorized 
approach. 
Nevertheless, both in $\pi^+\pi^-$ and $\pi^+\pi^-\gamma$, the form factor parametrizazion can be chosen
from the following options: 

-  `strong2020`
-  `cmd2`
-  `cmd3`
-  `bwsum2`
-  `bwsum3`
-  `snd`
-  `babar`
-  `besiii`
-  `kloe2`
-  `phokhara`

When you run BabaYaga, enter at the prompt the variable and value you want to
change and then type `run`. You can also type `help` to print a brief
description of the input parameters and their values or `quit` to abort the
run.

## Input parameters

- `fs`		final state (ee/gg/mm/pp/pi/mr/pr)
	- `ee` &rarr; $e^+e^-\to e^+e^-$.
	- `mm` &rarr; $e^+e^-\to \mu^+\mu^-$.
	- `gg` &rarr; $e^+e^-\to \gamma\gamma$.
	- `pp` &rarr; $e^+e^-\to \pi^+\pi^-$.
	- `pi` &rarr; $e^+e^-\to \pi^+\pi^-$ (only ISR corrections).
	- `mr` &rarr; $e^+e^-\to \mu^+\mu^-\gamma$.
	- `pr` &rarr; $e^+e^-\to \pi^+\pi^-\gamma$.
	- `er` &rarr; $e^+e^-\to e^+e^-\gamma$ (radiative Bhabha scattering).	
- `ecms` &rarr; center of mass energy, in GeV
- `thmin` &rarr; minimum scattering angle for negative charged leptons (pions) in the final state, in degrees
- `thmax` &rarr; maximum scattering angle for negative charged leptons
  (pions) in the final state, in degrees  
  &emsp;&emsp;&emsp;&emsp;&emsp;(positive charged leptons or pions are cut between 180&deg;-`thmax`
  and 180&deg;-`thmin`)
- `thgmin` &rarr; minimum scattering angle for the signal photon, in degrees
- `thgmax` &rarr; maximum scattering angle for for the signal photon, in degrees
- `zmax` &rarr; maximum acollinearity angle between finale state leptons/photons, in degrees
- `emin` &rarr; minimum energy for leptons in the final state, in GeV
- `egmin` &rarr; minimum energy for the signal photon, in GeV
- `massmin` &rarr; minimum invariant mass of the $\ell^+\ell^-$ system, in GeV
- `massmax` &rarr; maximum invariant mass of the $\ell^+\ell^-$ system, in GeV
- `chtag` &rarr; charged-particle tagging for radiative Bhabha scattering (`fs er`).
  It selects how many of the final-state $e^\pm$ must be detected, i.e. lie within
  the angular and energy acceptance for charged particles (as defined in `cuts.F`);
  the signal photon is always required to pass the photon selection (`egmin`, `thgmin`, `thgmax`):
        - `1` &rarr; both $e^+$ and $e^-$ detected (double tagging)
        - `2` &rarr; at least one of $e^+$, $e^-$ detected (single tagging)
        - `3` &rarr; neither $e^+$ nor $e^-$ detected (no tagging): the leptons
                     escape along the beam pipe and only the photon is observed
		     
- `nev` &rarr; number of events to be generated
- `path` &rarr; directory where to store output files. In *nix systems, the directory is automatically created.
- `saveevents` &rarr; if saving an ascii file where weighted or unweighted (according to `mode`) events are save. The file is `path/events.dat`.
- `iffpi` — How the pion form factor $F_\pi(q^2)$ is introduced in the calculation:

  - For radiative $\pi^+\pi^-\gamma$ (pr):
    - `0` → Pion form factor off
    - `1` → Pion form factor $\text{F}\times\text{sQED}$
    - `2` → Pion form factor GVMD
    - `3` → Pion form factor FsQED


  - For $\pi^+\pi^-$ production (pp):
    - `0` → Pion form factor off
    - `1` → Pion form factor $\text{F}\times\text{sQED}$
    - `2` → Pion form factor GVMD
    - `3` → Pion form factor FsQED

  > **REMARK:** For treatments beyond $F \times \text{sQED}$, setting `iffpi = 3` is recommended. It is computationally more efficient and applicable to any pion form factor parametrization, provided it satisfies sum rules and dispersion relations to a given accuracy. 

- `iFSRdisp` — Toggles structure-dependent Final-State corrections (i.e. virtual corrections where the virtual photon connects exclusively to final-state pion legs):
    - `0` → Final-State corrections evaluated in $F \times \text{sQED}$
    - `1` → Final-State corrections evaluated in GVMD or FsQED (depending on whether `iffpi = 2` or `3`)
	
- `what_ffpi` &rarr; to set which parametrization of the pion form factor must be used.
- `arun`	  &rarr; sets $\alpha(q^2)$ routine:
 	- `off`   &rarr; sets alpha running off
	- `nsk`   &rarr; `NSK` parameterization by Fedor Ignatov
	- `hadr5` &rarr; `HADR5N16` routine
	- `hmnt`  &rarr; `HMNT` routine
- `mode` &rarr; sets if the requested number of events (nev) are `weighted` or `unweighted`
- `eps` &rarr; sets the soft/hard photon energy separator, in `ecms/2` units.
		Results are completely independent from its choice (provided it is small)
- `ord` &rarr; it sets which photonic radiative corrections are included:
	- `born` means Born cross section,
	- `alpha` means cross section at order alpha
	- `exp` is the best, exponentiated cross section
- `model` &rarr; it sets the model for radiative corrections.
	- `matched` is the best one
	- `ps` is very similar to older `BabaYaga@NLO` releases, also in this case the ps is active only for non radiative process.
- `seed` &rarr; an integer number to initialize the random number generator
- `nphot` &rarr; only a fixed number of `nphot` (hard) photons are generated. A negative value means all possible photons
- `nwrite` &rarr; output files in `path` are written every `nwrite` events, if `nwrite` is set to a negative value, output is written approximately every `-nwrite` seconds
- `nsearch` &rarr;	nsearch events are generated to find the maximum value of the cross section, after which also events unweightening is started.
- `verbose` &rarr; it toggles some verbose output, only for debugging
- `sdmax` &rarr; the starting maximum value for the cross section
* `phidec` — A 3-digit integer to select additional Final State Radiation (FSR) corrections for $\pi^+\pi^-\gamma$ production:

  > **REMARK:** These corrections are suited for describing processes at center-of-mass energies up to $\sqrt{s} \simeq 1\text{ GeV}$.

  * First digit (0/1): Controls whether $\chi\text{PT}$ bremsstrahlung corrections are active (`1`) or off (`0`).
  * Second digit (0/1/2/3): Controls direct $\phi$ decays through scalar mesons ($\sigma, f_0$):
    * `0` → Off
    * `1` → KK model, as in [arXiv:0706.3027](https://arxiv.org/abs/0706.3027)
    * `2` → "No structure" model, as in [arXiv:0706.3027](https://arxiv.org/abs/0706.3027)
    * `3` → KLOE model, as in [arXiv:hep-ph/0512047](https://arxiv.org/abs/hep-ph/0512047)
  * Third digit (0/1): Controls double-resonant $\phi$ decays (off = `0`, on = `1`). When active, it is implemented as in [arXiv:0706.3027](https://arxiv.org/abs/0706.3027).


## User modifiable routines
 
The subroutines the user may need to modify are:
- `cuts` (in the file `cuts.F`), used to impose event selection
	criteria on the generated events. Cuts are always performed
	in the lab reference frame.
- `initstorage` (in the file `routines.F`): it initializes the environment
	to store unweighted/weighted events in the `events.dat` file.
- `eventstorage` (in the file `storage.F`): it stores the
	unweighted/weighted events in the event file. By default, it saves the
	four-moment of the final state $\ell^+,\ell^-$, and the emitted photons.
	Any other event variable can be of course saved.

## Output files

The output files are saved in the `path` directory. The files are
- `events.dat`: it is the file where unweighted/weighted events are stored, if `saveevents` is set to `yes`.

  Each event is written sequentially as:
  ```text
  #EVENT <N>
  <WEIGHT>
  <KINEMATICS>
  ```
  *N.B.* Even in unweighted mode, an event's weight can be different from 1. This occurs when a bias is present, such as an underestimation of the maximum upper-bound value during the pre-run. To ensure statistical consistency, the weight in those cases is set to weight/weight_max.
  
- `statistics.txt`: it is the file (dumped every `nwrite` points) where cross sections, statistics information,
  input parameters, etc. are printed. After the input parameters entered by the user, the weighted
	integrated cross section is printed. It is subdivided by photon multiplicity: the single cross sections
	depend on the `eps`  parameter but the sum does not. After weighted cross section information, the
	unweighted events statistics is reported. The user must pay attention to the "biases" cross sections:
	they account for the biases due to negative weights events (highly improbable, we never saw them) and
	unweightening failure due to an under-estimated maximum of the differential cross section. The
	latter bias is usually negligible, its size is estimated by the corresponding cross section.
-	distribution files: in these files some differential distribution,
	calculated with weighted events, are written. The file names should be self-explaining and the data
	are in the form (e.g. to be plot easily with `gnuplot`)
	lower bin edge - differential cross section - corresponding error
  
## Input card and default cuts
An input card (`input_rad`) that generates 10k events (with arbitrary cuts) at order
exp for the radiative process $\mu^+\mu^-\gamma$ is provided.

The authors

Andrea, Carlo, Ettore, Francesco, Fulvio, Guido, Marco, Mauro, Oreste
<br>
<br>

#### Footnote
Former developers include G. Balossini, L. Barz&egrave;, E. Budassi and C. Bignamini.
