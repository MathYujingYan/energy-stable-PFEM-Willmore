# Example 1: first-order scheme, expanding circle

Reproduces the first-order convergence results in Fig. 1 .

Run `test_order_circle_first_U0.m` in MATLAB.
- `nonuniform = true`: nonuniform initial mesh (Fig. 1, top middle)
- `nonuniform = false`: uniform initial mesh (Fig. 1, top left)

Parameters: lambda = 0, T = 1, N = 32*2^k, dt = 0.1*4^(-k), k = 0,...,4.
