# EOS26 lightcone sets, z = 5–9

Each folder `set_NN` holds one column of the EOS26 simulation's lightcone: 300 × 300 cMpc across the line of sight and z = 5–9 along it (1455 cMpc). The columns are cut out of the rectilinear lightcone of the simulation, which has 1500³ cells of 1.5 cMpc (a 2250 cMpc box), so each set has 200 × 200 × 971 cells. The sets do not overlap; `sets.csv` gives the corner of each in the box and its number of galaxies. The model is the one named in the `run` attribute of the files (EOS26 is the fiducial model).

## `lightcone.h5`

| Dataset | Shape | Unit | |
|---|---|---|---|
| `density` | (200, 200, 971) | | matter overdensity δ |
| `neutral_fraction` | (200, 200, 971) | | neutral hydrogen fraction x_HI |
| `lightcone_distances` | (971,) | cMpc | comoving distance of each slice from the observer |
| `lightcone_redshifts` | (971,) | | redshift of each slice |
| `node_redshifts` | (92,) | | redshifts of the simulation snapshots |
| `box_planes` | (971,) | | plane of the simulation box that each slice shows |

The first two axes are across the line of sight and the last one is along it, with the distance increasing. The slices are 1.5 cMpc apart. Each slice is the box at its own redshift, interpolated linearly between the two snapshots around it (snapshots are spaced by 2 % in 1 + z). The fields are in real space, without redshift-space distortions. Along the line of sight the box repeats every 2250 cMpc, which is longer than a set, so no structure appears twice in a set.

## `galaxies.h5`

All galaxies in the column with M_UV < −16, one dataset per property, sorted by distance:

| Dataset | Unit | |
|---|---|---|
| `x`, `y` | cMpc | position across the line of sight from the set's corner (the first two axes of `lightcone.h5`, cell i covers 1.5 i to 1.5 (i + 1)) |
| `distance` | cMpc | comoving distance from the observer |
| `redshift` | | cosmological redshift at that distance |
| `node_redshift` | | redshift of the snapshot the galaxy comes from |
| `halo_mass` | Msun | halo mass |
| `stellar_mass` | Msun | stellar mass |
| `sfr` | Msun/yr | star formation rate |
| `muv` | mag | absolute UV magnitude (AB), without dust |
| `metallicity` | Z_sun | gas metallicity |

The galaxies come from the halo catalogues of the simulation's snapshots (coeval boxes), one catalogue per snapshot redshift. They are not a halo field interpolated between snapshots, as the density and x_HI slices are. Halos cannot be interpolated in time, so each slice of the lightcone takes the galaxies in its plane of the box from the single snapshot nearest to it (in comoving distance). The galaxies of a set are therefore made of slabs along the line of sight, one per snapshot and about 50–65 cMpc thick at z = 5–9. All galaxies in a slab have the positions and properties they have in that snapshot, and `node_redshift` gives the snapshot of each galaxy. Every galaxy appears once.

The distance of a galaxy is that of its position in the box. Its redshift is the cosmological one at that distance, as there are no peculiar velocities in these files.

M_UV is computed from the star formation rate with the SFR-to-UV conversion of Nikolic et al. (2026), which depends on the stellar mass, SFR and redshift. No dust attenuation is applied. The metallicity is the one 21cmFAST uses (Davies et al. 2025, Eqs. 14 and 15).

The simulation has halos above 5 × 10⁹ Msun only, so galaxies in smaller halos are missing. Near M_UV = −16 this makes the catalogue incomplete at the higher redshifts of the sets: its UV luminosity function turns over at M_UV ≈ −15.6 at z = 6, −16.0 at z = 7.9 and −16.3 at z = 10. Above z ≈ 8 a part of the galaxies near M_UV = −16 is therefore missing.

## Reading the files

```python
import h5py

with h5py.File("set_00/lightcone.h5") as f:
    x_hi = f["neutral_fraction"][()]
    z = f["lightcone_redshifts"][()]
with h5py.File("set_00/galaxies.h5") as f:
    gal = {k: f[k][()] for k in f}
```
