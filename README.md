# EDMILT: High-Resolution Reconstruction for Multidimensional Laplace NMR

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
![MATLAB](https://img.shields.io/badge/MATLAB-code-orange.svg)
[![Paper](https://img.shields.io/badge/J._Phys._Chem._Lett.-2021-green.svg)](https://doi.org/10.1021/acs.jpclett.1c01022)

![EDMILT graphical abstract](GA.png)

**EDMILT** is a general method for **high-resolution reconstruction of multidimensional Laplace NMR** data, i.e., the multidimensional inverse Laplace transform (ILT) of relaxation and diffusion measurements.

Laplace NMR (e.g., diffusion *D* and relaxation *T*1/*T*2 experiments) reveals molecular motions and spin interactions that conventional Fourier NMR cannot access. Unlike Fourier NMR, however, it requires solving an ill-posed inverse Laplace transform, and existing reconstruction methods often suffer from peak broadening and fail to resolve congested peaks, especially in multidimensional experiments. Combining a tensor (Kronecker-product) formulation for high-dimensional problems with a sparsity assumption and an efficient interior-point optimization algorithm, EDMILT reconstructs multidimensional Laplace NMR spectra with high resolution from exponentially decaying relaxation and diffusion data acquired on commercial NMR instruments.

## Features

- Works for **any number of Laplace dimensions** (2D, 3D, ...): each dimension's kernel is given separately and combined automatically by Kronecker products.
- Supports any exponential kernel, e.g., diffusion (*D*), *T*2 relaxation, and *T*1 inversion recovery.
- **SVD compression** of the combined kernel for fast, memory-efficient reconstruction.
- **ℓ1-regularized, non-negative** reconstruction solved with a truncated Newton interior-point method (TNIPM) adapted from Kim *et al.*
- Simple one-line interface: `X = EDMILT(K, Y, lambda)`.

## Requirements

- MATLAB (no additional toolboxes are required).

## Getting Started

1. Download this repository (green **Code** button → **Download ZIP**, or `git clone https://github.com/EricLin1993/EDMILT.git`).
2. In MATLAB, change the current folder to the repository folder.
3. Run the example script [`Simulation_2D.m`](Simulation_2D.m). It simulates a 2D Laplace NMR dataset containing four exponentially decaying components, reconstructs it with EDMILT, and plots the resulting 2D Laplace spectrum.

## Using EDMILT on Your Own Data

```matlab
X = EDMILT(K, Y, lambda);
```

| Argument | Description |
|---|---|
| `K` | cell array of 1D Laplace kernels, one per dimension: `K{1}`, `K{2}`, ... Each `K{i}` has size (number of acquired points) × (number of grid points) in dimension *i*. |
| `Y` | acquired multidimensional data; `ndims(Y)` must equal the number of kernels, and `size(Y, i)` must equal `size(K{i}, 1)`. |
| `lambda` | ℓ1 regularization parameter (e.g., `0.01`). |
| `X` | reconstructed multidimensional Laplace spectrum on the grid defined by the kernels. |

Example: a 2D *D*–*T*2 experiment with gradient factors `b` and echo times `t2`:

```matlab
Dgrid  = logspace(-11, -8, 64);        % diffusion coefficient grid (m^2/s)
T2grid = logspace(-3, 0, 64);          % T2 grid (s)
K{1} = exp(-b(:) * Dgrid);             % diffusion kernel
K{2} = exp(-t2(:) * (1 ./ T2grid));    % T2 relaxation kernel
X = EDMILT(K, Y, 0.01);                % Y has size [length(b), length(t2)]
figure, contour(T2grid, Dgrid, X, 30); set(gca, 'XScale', 'log', 'YScale', 'log');
xlabel('T_2 (s)'); ylabel('D (m^2/s)');
```

## Repository Structure

```
EDMILT/
├── EDMILT.m          main function: multidimensional ILT reconstruction
├── TNIPM_ILT.m       non-negative ℓ1-regularized least squares solver (TNIPM)
├── Simulation_2D.m   example: 2D simulated Laplace NMR data
└── GA.png            graphical abstract
```

## Citation

If you use this code in your research, please cite:

E. Lin, V.-V. Telkki, X. Lin, C. Huang, H. Zhan, Y. Yang, Y. Huang, and Z. Chen, "High-resolution reconstruction for multidimensional Laplace NMR," *The Journal of Physical Chemistry Letters*, vol. 12, no. 21, pp. 5085–5090, 2021. doi: [10.1021/acs.jpclett.1c01022](https://doi.org/10.1021/acs.jpclett.1c01022)

```bibtex
@article{Lin2021EDMILT,
  author  = {Lin, Enping and Telkki, Ville-Veikko and Lin, Xiaoqing and Huang, Chengda and Zhan, Haolin and Yang, Yu and Huang, Yuqing and Chen, Zhong},
  title   = {High-Resolution Reconstruction for Multidimensional Laplace {NMR}},
  journal = {The Journal of Physical Chemistry Letters},
  volume  = {12},
  number  = {21},
  pages   = {5085--5090},
  year    = {2021},
  doi     = {10.1021/acs.jpclett.1c01022}
}
```

The solver is adapted from the truncated Newton interior-point method; please also cite:

S.-J. Kim, K. Koh, M. Lustig, S. Boyd, and D. Gorinevsky, "An interior-point method for large-scale ℓ1-regularized least squares," *IEEE Journal of Selected Topics in Signal Processing*, vol. 1, no. 4, pp. 606–617, 2007. doi: [10.1109/JSTSP.2007.910971](https://doi.org/10.1109/JSTSP.2007.910971)

## Related Projects

- [SCREEN](https://github.com/EricLin1993/SCREEN): a general reconstruction method for multidimensional sparse sampling NMR (Fourier, mixed Fourier–Laplace, and Laplace).
- [GRIN-Toolbox](https://github.com/EricLin1993/GRIN): a versatile MATLAB toolbox (with GUI) for regularized inversion in NMR and MRI.
- [SpEMSK](https://github.com/EricLin1993/SpEMSK): self-navigated motion detection and spoke-reordering dynamic reconstruction for musculoskeletal 3D radial MRI (Medical Image Analysis, 2027).

## License

This project is released under the [Apache License 2.0](LICENSE). `TNIPM_ILT.m` is adapted from the l1_ls package by K. Koh, S.-J. Kim, and S. Boyd and remains subject to its original terms.

## Contact

Feedback, bug reports, and research collaborations are welcome. Please open a [GitHub issue](https://github.com/EricLin1993/EDMILT/issues) or contact:

**Enping Lin, Ph.D.**
- Email: enpinglin2023@gmail.com
- Email: enpinglin@qq.com
