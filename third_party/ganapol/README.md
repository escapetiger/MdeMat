# Ganapol reference studies

These are independent infinite-medium transport and inverse-transform
reference calculations. They are scientific benchmark cases, rather than
finite element or finite difference PDE simulations. No physical mesh is
constructed, so their common result declares `MeshType="notApplicable"`.
The computational API `ganapolReference` and the numerical routines in
`utils/` retain their mathematical interfaces.

```matlab
addpath(fullfile(projectRoot,"third_party","ganapol"));
r = ganapolPlaneIsotropicStudy(smoke=true);
disp(r.Tables.Flux);
```

| Entry | Preserved study |
| --- | --- |
| `ganapolPlaneIsotropicStudy` | Plane isotropic source, scattering-ratio sweep `0.1:0.2:0.9` |
| `ganapolPlaneBeamScatteringStudy` | Plane beam, scattering-ratio sweep `0.1:0.2:0.9` |
| `ganapolPlaneBeamInteractionStudy` | Plane beam at scattering ratio `0.9`, scalar interaction-factor sweep `-1:0.25:1` |
| `ganapolPlaneBeamDirectionStudy` | Plane beam at scattering ratio `0.7`, direction sweep `0.1:0.2:0.9` |
| `ganapolPlaneStepStudy` | Plane step source, scattering-ratio sweep `0.1:0.2:0.9` |
| `ganapolSphereIsotropicStudy` | Spherical isotropic source, P3 phase `[1,.5,.3,.2]`, scattering-ratio sweep |
| `ganapolCylinderIsotropicStudy` | Cylindrical isotropic source, P3 phase `[1,.5,.3,.2]`, original scattering ratio `0.1` |
| `ganapolFourierStudy` | All nine original inverse-transform comparisons, including the explicitly unconverged finite-cutoff comparisons 5 and 6 |

Every entry returns the standard example fields (`Version`, `Problem`,
`Experiment`, `MeshType`, `State`, `Solution`, `Tables`, `Report`, `Manifest`,
`Visualization`, `Details`); version remains `1.0.0`. Transport tables appear
under `Tables.Flux`, Fourier comparisons under `Tables.Validation`. Original
numeric reference arrays remain available as `Details.Reference`.

The shared execution options are `plot=false`, `outputDirectory=""`,
`overwrite=false`, `smoke=false`, `research=struct()`, and `verbose=false`.
These third-party adapters own their parameter validation privately; they do
not depend on development fixtures or the toolbox example-configuration layer.
Transport smoke runs evaluate the first two positions while preserving every
original parameter-sweep value and inversion/quadrature setting. They disable
figures and persistence. Full default research runs retain all original
spatial sample vectors, including the deliberate repeated transition point
in radial studies. Fourier smoke preserves all nine transform cases.

A bounded normal reference study can export all its tables and exact numeric
arrays without creating figures:

```matlab
r = ganapolSphereIsotropicStudy( ...
    research=struct("study",struct("maxPoints",2)), ...
    outputDirectory=fullfile(tempdir,"ganapol-sphere"));
```

`research.study.maxPoints` accepts a positive integer or `Inf`. Model scans
are declared explicitly in each entry; these fixed reference drivers reject
unused `research.config` patches. For custom physical parameters use the
independent `ganapolReference` calculation API directly.

Source singularities retain their physical `Inf` values at the origin. A
completed run is not an accuracy certificate: the report records
`Assessment="UNVERIFIED"`, and the Fourier table marks unconverged comparison
integrals explicitly. No tolerance or original numerical assertion is relaxed.
