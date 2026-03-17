# Opsin Photoreception Simulation

An interactive simulation of animal opsin photoreception, written in C with raylib for graphics. The app visualizes:

![Opsin photoreception simulation](screenshot.png)

- opsin as a seven-transmembrane GPCR embedded in a membrane
- 11-cis retinal bound in the receptor pocket through a Schiff-base linkage
- photon-triggered retinal isomerization toward an all-trans state
- downstream G-protein signaling, cGMP reduction, channel closure, and hyperpolarization
- a 3D retinal view based on the PubChem retinal conformer for CID 638015

## Run

```sh
./run.sh
```

Or build manually:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/opsin_photoreception
```

## Controls

- `SPACE` or `Fire Photon`: launch a photon at the opsin pocket
- Drag or scroll the wavelength slider: tune wavelength from 380 to 700 nm
- `A`: toggle autoplay
- `R`: reset the cycle
- `H`: show or hide the help overlay
- Right-drag in the 3D panel: orbit the retinal conformer

## Notes

- The 3D panel uses heavy-atom coordinates derived from the PubChem 3D conformer for retinal.
- The dark-state 11-cis geometry is shown as a conceptual bend that morphs into the sourced all-trans conformer on activation.
- The activation logic is intentionally educational rather than biophysically exhaustive: wavelength tuning modulates spectral overlap with a rod-like peak near 500 nm.

## Sources

- [Opsin](https://en.wikipedia.org/wiki/Opsin)
- [Retinylidene protein](https://en.wikipedia.org/wiki/Retinylidene_protein)
- [PubChem retinal conformer, CID 638015](https://pubchem.ncbi.nlm.nih.gov/compound/638015#section=3D-Conformer)
- [raylib cheatsheet](https://www.raylib.com/cheatsheet/cheatsheet.html)
