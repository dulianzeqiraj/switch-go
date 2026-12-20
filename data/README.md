# Fushë-Kuqe aquifer data

`Fushe_Kuqe_All_Data.xlsx` holds the data of the Fushë-Kuqe aquifer, Albania, from which Section 5 of the
article is computed. The same workbook is part of the RELIC-GO code (https://github.com/dulianzeqiraj/relic-go),
which builds from it the sections A–A′ and the model cases of wells 503 and 341 kept in `../fk/input/`.

## Ownership and permission

The data are the property of the Albanian Geological Survey and of Arjan Beqiraj and are included here with
their permission.

- Aquifer boundary and wells (Gauss–Krüger coordinates, hydraulic conductivity): Albanian Geological Survey.
- Water chemistry (sheets 5, 6 and 7): compiled from Cenameri, S., & Beqiraj, A. (2017). Assessment of
  seawater intrusion in Fushe Kuqe aquifer, Albania. Bulletin of the Geological Society of Greece, 50(2),
  665–670. https://doi.org/10.12681/bgsg.11772 (the sheet names carry 2016, the year of the volume).

When using the data, please cite the article of Cenameri and Beqiraj for the chemistry and acknowledge the
Albanian Geological Survey for the boundary and the wells. Coordinates are Gauss–Krüger (Krasovsky 1940 ellipsoid, zone 4).

## Sheets

| Sheet | Content |
|---|---|
| `1_Summary` | overview |
| `2_All_Wells` | 180 wells: ID, Gauss–Krüger X and Y, hydraulic conductivity K (given for 43 wells), nitrate, DRASTIC index and its factors, and whether the well lies inside the aquifer |
| `3_Boundary_Coords` | boundary polygon of the aquifer (3411 vertices) |
| `4_Inside_With_K` | wells inside the aquifer with their hydraulic conductivity |
| `5_Cenameri2016_Chemistry` | chemical analyses of wells 503, 341, 340 and 193 (Table 1 of Cenameri and Beqiraj) |
| `6_Cenameri2016_Cl_Trend` | chloride of wells 503 and 341 in 1984, 1999 and 2001 (Table 2 of Cenameri and Beqiraj) |
| `7_Cenameri2016_SWI_Facts` | summary facts on seawater intrusion |

This code reads sheets 5 and 6 (`../fk/sw_fk_obs.m`); the RELIC-GO code uses the others to build the sections.

## Terms of use

The code of this repository is under the MIT license (`../LICENSE`); the data are not. They remain the
property of their owners and are redistributed with their permission to reproduce the results of the
article. For any other use, please contact the owners.
