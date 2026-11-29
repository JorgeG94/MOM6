Workaround: write the loop as `!$omp target teams distribute parallel do reduction(+: array)` (see <07> for why not `target teams loop`).

In the application where this was found (MOM6 `reproducing_sum`), the array reduction is on the digits of an extended-precision sum, and every global sum came out wrong (total ocean mass about `4.87E+32` kg instead of `5.28818E+18`).
