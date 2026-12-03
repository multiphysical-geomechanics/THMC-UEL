# THMC-UEL: Abaqus user element for coupled THMC processes

Developed by Xiang Zhou in the Multiphysical Geomechanics group,
University of Colorado Boulder (PI: Yida Zhang). https://www.yidazhanggroup.com/code/

An Abaqus user-defined element (UEL) for coupled thermal-hydraulic-mechanical-chemical (THMC) processes in saturated geological media. The element is a three-dimensional 8-node brick with full (8-point) Gauss integration; its nodal variables are the displacements, pore pressure, temperature and chemical molar concentration.

## Contents

- `uel_THMC.for`: the UEL subroutine (Fortran)
- `Supplimentary document.docx`: detailed usage instructions
- Six verification examples, each with an Abaqus input file and a `THMCProps.inp` material file:
  - `HM Coupling/`: 1D consolidation; Mandel's problem
  - `THM Coupling/`: 1D thermoporoelastic bar; cylindrical heat source
  - `THMC Coupling/`: ATLAS heating test; chemical species transport
- `README.txt`: the original notes from the first release

## Usage

To run an example with `uel_THMC.for`, adjust the `numElem` value in the subroutine to match the example's mesh before submitting the job in Abaqus. See the supplementary document for details.

## How to cite

If you use this code, please cite:

Zhou, X., & Zhang, Y. (2023). Implementation and verification of a user-defined element (UEL) for coupled thermal-hydraulic-mechanical-chemical (THMC) processes in saturated geological media. *International Journal for Numerical and Analytical Methods in Geomechanics*, 47(11), 2153–2190. https://doi.org/10.1002/nag.3556

A free copy of the accepted manuscript is available from the NSF Public Access Repository: https://par.nsf.gov/servlets/purl/10475898

## Acknowledgements

This material is based upon work supported by the National Science Foundation under Grant No. CMMI-2113474 and by the U.S. Department of Energy Nuclear Energy University Program under Award No. DE-NE0008771.

Any opinions, findings, and conclusions or recommendations expressed in this material are those of the author(s) and do not necessarily reflect the views of the National Science Foundation.

## License

BSD 3-Clause License; see [LICENSE](LICENSE).

## History

Xiang Zhou first released this code in his own GitHub account in 2022. With his permission it was moved to the group organization in December 2026. The code, examples and supplementary document are unchanged; this README, the LICENSE and CITATION.cff were added.
