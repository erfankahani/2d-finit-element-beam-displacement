# 2D Finite Element Analysis — Plane Stress with CST Elements (MATLAB)

**Finite Element Method course project**
**Team:** Erfan Kahani, Amirmohammad Tabatabaei

A **finite element solver written from scratch in MATLAB** for a 2D cantilever beam in **plane stress**. It uses **constant-strain triangle (CST)** elements on meshes made in **GiD**. The beam is solved for a **linearly varying distributed load** and for a **point load**, and the displacement at any point is found by interpolating with the element shape functions.

<p align="center"><img src="images/mesh1.png" width="720"></p>

## The problem

| Item | Value |
|---|---|
| Geometry | Beam 5 m long and 2 m high, fixed along its left edge |
| Material | E = 2.1 × 10⁶, ν = 0.25 (plane stress) |
| Load case 1 | Linearly varying distributed load along the top edge |
| Load case 2 | Point load of 1500 in the y direction at node 1 |
| Meshes (GiD) | Mesh 1: 200 elements / 121 nodes · Mesh 2: 40 / 30 · Mesh 3: 18 / 17 |

## Method

1. **Input.** `meshing_elements.xlsx` holds the node coordinates, element connectivity, supports and loaded nodes, all exported from GiD.
2. **Plane-stress matrix:**

$$D = \frac{E}{1-\nu^2}\begin{bmatrix}1 & \nu & 0\\ \nu & 1 & 0\\ 0 & 0 & \frac{1-\nu}{2}\end{bmatrix}$$

3. **CST element stiffness.** The strain–displacement matrix $B$ is built from the β and γ coefficients of each triangle, and the element stiffness is formed from $B^T D\,B$.
4. **Assembly** into the global stiffness matrix (2 degrees of freedom per node). Rows and columns of the fixed degrees of freedom are then removed.
5. **Consistent load vector.** The distributed load is integrated against the shape functions with **2-point Gauss–Legendre quadrature**.
6. **Solve** with a **Gauss–Jordan elimination** routine written for the project.
7. **Displacement at any point.** The program finds which triangle contains the point (`inpolygon`) and interpolates the nodal displacements with the shape functions $N_1, N_2, N_3$.

## How to run

1. Open MATLAB in this folder.
2. Run `finite_element.m`.
3. The displacement vectors for both load cases are printed. Then enter the **x** and **y** coordinates of the point whose displacement you want.

To analyze a different mesh, replace the data in `meshing_elements.xlsx` with that mesh's export from `mesh/exports/`. The lines marked `%MB` ("mesh-based") in the code depend on the mesh and need updating too.

**Requirements:** MATLAB R2019b or newer. No toolboxes are needed.

## Files

```
├── finite_element.m          # Solver: input, stiffness, loads, Gauss-Jordan, point displacement
├── meshing_elements.xlsx     # Input for mesh 1: nodes, elements, supports, loads
├── mesh/
│   ├── meshing1.gid/ ...     # GiD projects for the 3 meshes (open in GiD)
│   └── exports/              # GiD text exports of each mesh
├── images/mesh1.png
└── report/report_fa.pdf      # Project report (Persian)
```
