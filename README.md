English | [Polski](README.pl.md)

# spark-plug-fem

![A cutaway spark plug warms up from blue to yellow, next to it the temperature of its ceramic tip climbs from 20 C into the range where soot burns off](docs/assets/banner.webp)

[![CI](https://github.com/hapole0n/spark-plug-fem/actions/workflows/ci.yml/badge.svg)](https://github.com/hapole0n/spark-plug-fem/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-000080)](LICENSE)
![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-008080)

A spark plug calculated with finite elements in Python: the voltage inside it, the voltage it needs for a spark and the temperature of its ceramic tip. At full load the tip passes 500 C after 6.4 s and ends at 654 C. A gap of 1 mm needs 15.0 kV at the moment of the spark.

**No measurement was made.** The dimensions are typical for a plug with an M14 thread, the material values are typical values from textbooks, and the temperature and heat transfer of the gas are assumptions ([all values](notes/values.md)). The solver is checked against closed formulas, scikit-fem and a calculation in Ansys.

The project began in June 2026 as an assignment with Ansys Maxwell. My report called the object a glow plug. When I looked at the project file again, its parts were named Spark_plug, Center_Electrode and Resistor. It had been a spark plug all the time, so this repository is about a spark plug.

![The plug with a quarter cut away and the names of its parts](docs/assets/parts.png)

## Where the 12 V of June ended

![Two sections of the plug: in the upper one the voltage ends at the centre electrode, in the lower one it reaches the gap](docs/assets/voltage.webp)

The map of June shows less than 0.4 V at the end where the spark should be. The reason is in the project file. The whole centre electrode, 55 mm long, had got the material Ceramic5. The solver takes it as a non-conductor, so the 12 V ended at the rod behind it. The upper half of the film puts the materials of June into the plug of this repository: 0.07 V are left at the tip of the electrode. In the lower half the electrode conducts.

Ceramic5 is a permanent magnet in the Ansys library. The insulator had it too, with a relative permittivity of 1. Alumina has about 9.5. With it the capacitance of the plug rises from 2.6 to 15.7 pF.

![Voltage beside the plug from both calculations](docs/assets/june.png)

For a comparison of the two solvers the map of June was calculated again with the main sizes, the materials and the voltages of its project file. Beside the plug, where the picture in the report can be read, the difference is 0.24 and 0.21 V (root mean square) at 12 V. Nothing was fitted. The Ansys legend runs from -0.038 to 12.066 V. This solver stays between 0 and 12 V, the range that the voltage between two electrodes cannot leave.

The setup, the parts and the numbers of June are in [notes/2026-06-ansys.md](notes/2026-06-ansys.md).

## Voltage for a spark

![Two plugs under the same rising voltage, the narrow gap sparks first](docs/assets/gap.webp)

12 V are 1200 times too little for a spark. The coil has to deliver kilovolts, and more of them when the electrode burns away and the gap grows. The moment of the spark is taken as 10 bar and 600 K, which gives a gas 4.9 times as dense as air on a bench.

| Gap | On the bench, 1 bar | At the spark | Field at the edge of the electrode |
|---:|---:|---:|---:|
| 0.7 mm | 3.5 kV | 11.8 kV | 1.9 times |
| 0.9 mm | 4.2 kV | 14.1 kV | 2.1 times |
| 1.0 mm | 4.5 kV | 15.0 kV | 2.2 times |
| 1.1 mm | 4.8 kV | 15.9 kV | 2.3 times |
| 1.3 mm | 5.3 kV | 17.4 kV | 2.5 times |
| 1.5 mm | 5.8 kV | 18.7 kV | 2.8 times |

The last column compares with the field in the middle of the gap. A worn plug with a gap of 1.3 mm and an edge rounded to 0.4 mm needs 19.4 kV, 29 % more than a new one with 1 mm.

![Voltage for a spark against the gap](docs/assets/spark.png)

### How the voltage is found

An electron in a strong field knocks more electrons out of the gas. The spark comes when one avalanche grows to about exp(9.15), roughly 9400 electrons, before it reaches the other side. The finite elements give the field for 1 kV. Then the program follows five field lines through the gap, one from the middle of the electrode and four from its rounded edge. On each line it adds up the growth of the avalanche and looks for the voltage at which the sum reaches 9.15. The line with the lowest voltage decides.

At the edge the field is 2.2 times the field in the middle, but 0.2 mm further it is no longer stronger (1.0 times). That is why the sharp edge lowers the voltage by 7 % and not by half.

For parallel plates with 1 mm between them the same rule gives 4.6 kV on the bench. The formula fitted to measured voltages gives 4.3 kV. In the dense gas of the engine the two differ by 2 %.

## Heat of the ceramic nose

![Three plugs with noses of 8, 14 and 18 mm warm up, the shortest stays below 500 C](docs/assets/noses.webp)

The nose is the part of the ceramic that stands in the hot gas. It gives its heat to the shell only at its seat, so a longer nose gets hotter. Below about 500 C soot stays on it and conducts the voltage away. Above about 850 C it ignites the fuel before the spark. Plugs are therefore made with different noses, and the heat range in their type number tells which one it is.

![Temperature of the tip against the length of the nose for three loads](docs/assets/nose.png)

| Nose, full load | End temperature | 500 C after |
|---:|---:|---:|
| 8 mm | 477 C | never |
| 14 mm | 654 C | 6.4 s |
| 18 mm | 737 C | 5.6 s |

At full load the gas is assumed to have 1050 C and to pass 550 W/(m2 K), and the cylinder head has 120 C. At part load no nose reaches 500 C in this model, the one of 14 mm ends at 373 C. The copper in the electrode matters as well: without it the tip of the 14 mm plug would have 781 C and not 654 C.

These temperatures depend on the assumptions. If one value changes by a fifth, the 654 C move by:

| Assumption | -20 % | +20 % |
|---|---:|---:|
| temperature of the gas | -125 K | +123 K |
| heat transfer from the gas | -62 K | +49 K |
| conductivity of the ceramic | +23 K | -20 K |
| temperature of the head | -12 K | +12 K |
| heat transfer at the seat | -4 K | +4 K |
| contact with the head | +2 K | -2 K |
| emissivity | +4 K | -4 K |

## Is the solver right

![Error against the size of the triangles, and four results of the plug on finer meshes](docs/assets/convergence.png)

- Two layers between coaxial cylinders: the error falls with the square of the edge, down to 0.00004 V for 1 V.
- A heated rod and a cooling rod: formulas with a square and with Bessel functions.
- scikit-fem builds the same matrices on the mesh of the plug, the difference is below 1e-12.
- The heat that enters through the gas leaves through the head and the air. The energy of the field equals C U^2 / 2. The field added up along each line gives back the voltage between the electrodes.
- From the usual mesh to the finest one the capacitance changes by 0.8 %, the voltage for a spark by 0.2 % and the temperature by 0.1 %.

```mermaid
flowchart LR
    G[geometry.py: outline of the plug] --> M[mesh.py: triangles]
    M --> F[fem.py: matrices with the factor 2 pi r]
    F --> E[electric.py: voltage, capacitance, field lines]
    F --> H[heat.py: temperature in time]
    E --> B[breakdown.py: voltage for a spark]
    J[map of June 2026] --> C[june.py: comparison]
    F --> C
```

The triangles come from a small mesher in the package: points on all lines, a quadtree inside, some smoothing, then the triangulation of scipy. It checks that every border of a material is made of edges of triangles.

## What went wrong and what I changed

| Where | Mistake | Now |
|---|---|---|
| report, June | a spark plug called a glow plug | named correctly |
| Ansys model, June | the centre electrode did not conduct, no voltage at the gap | nickel alloy with a copper core |
| Ansys model, June | the insulator was a magnet material with permittivity 1 | alumina with 9.5 |
| report, June | copper terminal in the text, aluminium in the file, Ceramic5 not mentioned | the table in `data/` follows the file |
| field at the electrode | the mean over the triangles is too small at the metal, the voltage for a spark fell from 15.4 to 15.0 kV on finer meshes | a line is fitted through two rings of triangles, 15.0 and 15.0 kV |
| ground electrode | bevelled edges: the field in their corners grew with every finer mesh | edges rounded with 0.2 mm |
| Paschen's law | its textbook constants belong to stronger fields and give 17 % too much in the dense gas | the avalanche formula, Paschen stays in the chart as a check |

## Run it

```bash
git clone https://github.com/hapole0n/spark-plug-fem
cd spark-plug-fem
python3 -m venv .venv && . .venv/bin/activate
pip install -e ".[test,plots]"
sparkfem spark --gap 1.1 --edge 0.2
sparkfem heat --nose 12 --load full --seconds 30
sparkfem june
pytest
```

`sparkfem results` calculates every number of this page in a few minutes and writes [results.json](results.json). `python tools/films.py` draws the pictures. The films are also in the [release](https://github.com/hapole0n/spark-plug-fem/releases/tag/v1.0.0) as mp4. [notebooks/spark_plug.ipynb](notebooks/spark_plug.ipynb) goes through the calculation step by step.

```python
from sparkfem import Plug
from sparkfem.breakdown import density
from sparkfem.electric import Gap
from sparkfem.heat import Heat

print(Gap(Plug(gap=1.1)).spark(density(10, 600)).kv)
heat = Heat(Plug(nose=12))
print(heat.steady()[heat.nose])
```

## Structure

```text
src/sparkfem  mesh, geometry, fem, electric, breakdown, heat, materials, june, verify, experiments, cli
tests         53 tests: areas, closed formulas, scikit-fem, balances, breakdown, the map of June, the numbers of this page
notes, data   the Ansys calculation of June 2026 as text and tables, all assumed values
tools         cutaway view, films, charts, window style
```

## Limits

- The model is round. The bent ground electrode is a disc in the field calculation and is missing in the heat calculation. The thread, the hexagon and the bent electrode in the pictures are only drawn. So are the sparks.
- The gas has one mean temperature and one mean heat transfer for the whole engine cycle. A real tip swings a little with every combustion.
- The cylinder head has its end temperature from the start. In a cold engine it warms up too.
- There is no contact resistance for heat between ceramic, seal and shell. A real nose is probably hotter.
- The voltage for a spark is for dry air without fuel, for slowly rising voltage and clean electrodes. A coil needs a reserve above it. 10 bar and 600 K are one operating point: polarity, hot electrodes and turbulence are left out, and a supercharged engine needs a higher voltage because the gas is denser.
- At part load the model gives 373 C at the nose of 14 mm and 445 C at the longest one, both below the temperature at which soot burns off. Real plugs usually clean themselves there, so the assumed part load is probably too cold.
- The June map was read from the colours of a picture. One colour band is 1.4 V wide, so a part of the difference comes from the reading.

## About

Course: Modelling and Computer Simulation of Electrical Devices, master's degree, Lublin University of Technology. The Ansys calculation is from June 2026. The report and the project file are not here, because they contain a name that I do not publish and a CAD model signed by somebody else. About 40 rounded sizes of the metal parts in `june.py` and the places of the parts in `data/june_setup.csv` were read from that model. Its geometry is not here. Everything in this repository was written in December 2026.

The code is under the [MIT licence](LICENSE), the fonts in `tools/style/fonts` under the SIL Open Font License.

Oleh Kropyva, mail@kropyva.com
