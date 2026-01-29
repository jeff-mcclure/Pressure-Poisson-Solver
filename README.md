# Pressure-Poisson-Solver
MATLAB solver for fluid pressure inferred from spatiotemporally resolved velocimetry data. Solves a Poisson equation with the source term and boundary conditions determined by the velocity field and its derivatives. Allows the specification of a masked region of the domain. The type of boundary conditions for the Poisson equation are specified using the same mask array; supporting Dirichlet and Neumann boundary conditions for the pressure field.

Included are two scripts for validation and testing of the solver, one of which uses the analytical solution for the Taylor vortex for velocity fields, the other uses velocity fields sampled from a DNS solution of crossflow around a circular cylinder at Re = 100. Aside from testing purposes, they serve as an example of how to use the solver with practical data.

For a detailed description of the solver and how to use it, please refer to: [Pressure from PIV Guide](https://docs.google.com/document/d/1J7WaQQCwIbOZORH1rXcflO6fZNioOdOJalswd-w24Yw/edit?usp=sharing)
