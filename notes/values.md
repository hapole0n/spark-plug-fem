# Dimensions, materials and loads

Nothing on this page was measured, and no real product was taken apart. All numbers are typical values. Where a book is named, the value agrees with what such books give, but it is not copied from one certain table, so there are no page numbers.

## Dimensions (mm)

| Part | Value |
|---|---|
| Thread | M14, 19 long, calculated as a cylinder with a radius of 6.6 |
| Shell | sealing face 9.2, hexagon as a circle of 8.4, inside 4.5 around the nose |
| Insulator | 65.5 long, radius 2.3 at the tip, 4.7 at the seat, 5.7 in the shell, 5 outside |
| Nose, from the seat to the tip | 14, changed from 8 to 18 |
| Centre electrode | diameter 2.5, copper core 1.5, edge rounded with 0.1 (new) or 0.4 (worn), 1.5 longer than the insulator |
| Gap | 1.0, changed from 0.7 to 1.5 |
| Ground electrode | disc with a diameter of 2.7 and 1.3 thick, edge rounded with 0.2 |

## Materials

| Part | Heat conductivity at 20, 400, 800 C, W/(m K) | Heat capacity at 20, 400, 1000 C, J/(kg K) | Density, kg/m3 |
|---|---|---|---:|
| Insulator, alumina 95 % | 24, 10, 6.2 | 780, 1110, 1220 | 3700 |
| Electrode, nickel alloy | 45, 42, 50 | 450, 530, 600 | 8600 |
| Core, copper | 395, 375, 355 | 385, 415, 460 | 8930 |
| Shell and terminal, steel | 52, 43, 29 | 470, 600, 740 | 7850 |
| Glass seal with resistor | 3 | 800, 878, 1000 | 3000 |

Relative permittivity of alumina: 9.5. Metals and the glass seal have one voltage in the field calculation.

Compare: *CRC Handbook of Chemistry and Physics*, and Incropera and DeWitt, *Fundamentals of Heat and Mass Transfer*. The values of the glass seal are an estimate.

## Loads, means over the engine cycle

| | Full load | Part load | Idle |
|---|---:|---:|---:|
| Gas temperature, C | 1050 | 800 | 600 |
| Heat transfer from the gas, W/(m2 K) | 550 | 300 | 130 |
| Cylinder head, C | 120 | 105 | 90 |

At full load this gives about 0.5 MW/m2 on a cold wall, the order of magnitude in Heywood, *Internal Combustion Engine Fundamentals*. In the space around the nose the heat transfer falls evenly to a quarter at the seat. Thread and sealing face pass 8000 W/(m2 K) to the head. Outside the engine the air has 60 C and 25 W/(m2 K). Nose, electrode and the front of the shell radiate with an emissivity of 0.6 to walls with the temperature of the head.

## Limits for the nose

500 C for burning off soot and 850 C for igniting the fuel. Makers and handbooks give 450 to 500 C and 800 to 950 C.

## Breakdown of the gas

- Growth of an avalanche in air: Petcharaks, thesis, ETH Zurich, 1995. 1.6053 (E - 2.165)^2 - 0.2873 up to 7.943 kV/(mm bar), 16.7766 E - 80.006 above, critical sum 9.15.
- Measured sparking voltages of plane gaps: 24.22 x + 6.08 sqrt(x) kV, x in cm at 760 Torr and 20 C. Kuffel, Zaengl and Kuffel, *High Voltage Engineering*.
- Paschen's law with 15 1/(cm Torr), 365 V/(cm Torr) and 0.01, from the same book.
- Moment of the spark: 10 bar and 600 K, assumed.
