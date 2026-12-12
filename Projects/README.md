# NeoPZ branch `Unsatsoil`: projects of the unsaturated slope article

This branch contains the NeoPZ library and only the projects of the article *An adaptive finite element fully coupled
formulation for stability analysis of unsaturated soil slopes considering water-air flow caused by rainfall
infiltration* (D. L. Cecílio).

The material is `TPZMatUnsaturatedUPwPa` (`Material/Plasticity`): displacement u, water pressure p_w and air pressure
p_a, with the hydraulic laws of `TPZUnsaturatedHydraulics.h` and the Mohr–Coulomb return mapping `TPZYCMohrCoulombPV2`
of Cecílio (2026), J. Eng. Math. 157:10. The transient analysis and the factor of safety (FS) use `TPZUnsatAnalysis`
(`Analysis`) and the classes in `SlopeRandomFieldRefinement/`.

| project | article | what it computes |
|---|---|---|
| `TerzaguiMandel` | Section 4.1.1 | Terzaghi's and Mandel's problems (saturated consolidation), 8-node quadrilaterals |
| `UnsaturatedConsolidation` | Section 4.1.2 | unsaturated consolidation with active air, 8-node quadrilaterals |
| `LiakopoulosColumn` | Section 4.1.3 | Liakopoulos drainage test and the same column kept saturated, 8-node quadrilaterals |
| `Rahardjo2007` | Section 4.2 | Series B of Rahardjo et al. (2007): transient analysis and FS in time, three soils, seven rainfalls per soil |
| `UnsatAdensamento` | — | unsaturated consolidation with active air against the exact solution of the linearized problem (Catch2 test) |

Shared code:

* `UnsatCommon/` (headers only): material set-up, meshes, Newton analysis, the 8-node quadrilateral spaces
  (`UnsatQ8.h`) and the reference solutions (`UnsatReference.h`);
* `SlopeRandomFieldRefinement/`: the sources compiled by `Rahardjo2007` (`UnsatModel`, `UnsatAnalysis`,
  `RainTransient`, `LayerGMesh`, `PointLocator`, `HPMaterial`, `MualemTabelado.h`).

Each project has a `README.md` (in Portuguese) with its options and results.

## Build

```sh
cmake -S neopz -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_PLASTICITY_MATERIALS=ON -DBUILD_PROJECTS=ON -DUSING_MKL=ON
cmake --build build -j 8 --target TerzaguiMandel UnsaturatedConsolidation LiakopoulosColumn UnsatAdensamento Rahardjo2007
```

Catch2 v2.13.10, used only by `UnsatAdensamento`, is downloaded if it is not found.

## Series B runs

`Rahardjo2007 solo=<f10|f50|f100> I=<mm/h> modelo=<...>` computes one rainfall; the header of
`Rahardjo2007/main.cpp` lists all options. The models of the article are:

| article | options |
|---|---|
| (i) elastic skeleton, active air | `modelo=i` |
| (ii) elastic skeleton, passive air | `modelo=ii` |
| (iii) rigid skeleton, passive air | `modelo=iii` (default) |
| (iv) rigid skeleton, active air | `modelo=i E=2e7` (E = 20 GPa in the transient analysis) |

Bishop's parameter equal to the degree of saturation: `chi=sw`; van Genuchten retention curve: `retencao=vg avg=<1/kPa>
nvg=<n>`; Mualem's law for the relative permeability to air: `kra=mualem`; lower bound of k_ra: `kramin=<value>`. The
option `modelo=iv` of the code (elastoplastic skeleton in the transient analysis) is not used in the article.

The run lists are in `Rahardjo2007/cluster/casos_*.txt` (one run per line: name and options);
`Rahardjo2007/cluster/rah.sbatch` runs a list.
