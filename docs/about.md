# About

**AdaptOSOP – Adaptive Open Structural Optimization Platform**, version 0.23.0.

| | |
|---|---|
| Author | D. Nguyen Kien |
| Affiliation | School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam |
| Email | [d.nguyenkien@haui.edu.vn](mailto:d.nguyenkien@haui.edu.vn) or [nkdung@hotmail.com](mailto:nkdung@hotmail.com) |
| ORCID | [0000-0002-6406-1158](https://orcid.org/0000-0002-6406-1158) |
| Copyright | © 2026 D. Nguyen Kien. All rights belong to the author. |
| License | MIT |

## License

AdaptOSOP is released under the MIT License: you may use, copy, modify and distribute it, provided that the copyright notice and the license text are kept. See the `LICENSE` file in the repository.

## How to cite

If you use AdaptOSOP in research, please cite it. The citation metadata is in `CITATION.cff`, and GitHub shows it under **"Cite this repository"**.

```bibtex
@software{NguyenKien_AdaptOSOP_2026,
  author  = {Nguyen Kien, D.},
  title   = {{AdaptOSOP - Adaptive Open Structural Optimization Platform}},
  version = {0.23.0},
  year    = {2026},
  url     = {https://github.com/D-NguyenKien/AdaptOSOP},
  license = {MIT}
}
```

Please also cite Gmsh, which AdaptOSOP uses for geometry and meshing, and the original papers of the methods you use, for example:

- C. Geuzaine, J.-F. Remacle. Gmsh: a 3-D finite element mesh generator with built-in pre- and post-processing facilities. *Int. J. Numer. Methods Eng.* 79(11):1309–1331, 2009. [doi:10.1002/nme.2579](https://doi.org/10.1002/nme.2579)
- M. P. Bendsøe. Optimal shape design as a material distribution problem. *Struct. Optim.* 1:193–202, 1989 (SIMP). [doi:10.1007/BF01650949](https://doi.org/10.1007/BF01650949)
- K. Svanberg. The method of moving asymptotes – a new method for structural optimization. *Int. J. Numer. Methods Eng.* 24(2):359–373, 1987 (MMA). [doi:10.1002/nme.1620240207](https://doi.org/10.1002/nme.1620240207)
- K. Svanberg. A class of globally convergent optimization methods based on conservative convex separable approximations. *SIAM J. Optim.* 12(2):555–573, 2002 (GCMMA). [doi:10.1137/S1052623499362822](https://doi.org/10.1137/S1052623499362822)
- B. S. Lazarov, O. Sigmund. Filters in topology optimization based on Helmholtz-type differential equations. *Int. J. Numer. Methods Eng.* 86(6):765–781, 2011 (PDE filter). [doi:10.1002/nme.3072](https://doi.org/10.1002/nme.3072)
- F. Wang, B. S. Lazarov, O. Sigmund. On projection methods, convergence and robust formulations in topology optimization. *Struct. Multidisc. Optim.* 43:767–784, 2011 (Heaviside projection). [doi:10.1007/s00158-010-0602-y](https://doi.org/10.1007/s00158-010-0602-y)

The [technical report](TECHNICAL_REPORT.md) names the source of every method it implements.

## Third-party software

AdaptOSOP needs NumPy, SciPy, Matplotlib, PyVista, VTK and ImageIO (BSD-style or MIT licenses) and Gmsh. The AdaptOSOP package contains none of their code: pip installs each of them as a separate package from its own project. Gmsh is free software under the GNU General Public License: its LICENSE file states GPL version 2 or later, with exceptions, while the metadata of the gmsh 5 package on PyPI declares the GNU Affero GPL version 3 or later; see [gmsh.info](https://gmsh.info) for the current terms. Gmsh includes OpenCASCADE (LGPL). Optional components, each under its own license, are CalculiX (GPL, run as a separate program), NLopt, IPOPT, pyamg, PETSc, PyMFEM, pypardiso, FreeCAD and the MCP Python SDK.

What this means in practice:

- Installing and running AdaptOSOP, for research, teaching or commercial work, is use of the software; the licenses of AdaptOSOP and Gmsh place no conditions on it, and the results you compute (data, figures, STEP and STL files) are yours.
- AdaptOSOP's MIT License is compatible with the GPL and the AGPL, so AdaptOSOP and Gmsh can be combined on the user's computer.
- Anyone who distributes AdaptOSOP **together with Gmsh** as one product (an installer, a container image, a bundled application) must follow Gmsh's license for that product, including providing Gmsh's source code. AdaptOSOP's own releases on GitHub and PyPI do not bundle Gmsh.
