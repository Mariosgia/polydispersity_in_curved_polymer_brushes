# Paper
The paper can be found for free at https://arxiv.org/abs/2404.07069 

## Cite Us

If you use the code above to publish scientific papers, please kindly cite our paper and acknowledge the usage of our code.

Giannakou, M.; Borisov, O., Schmid, F., J. Chem. Phys. 161, 014903 (2024)

# Instructions on how to use the code

In this repository you can find the code for the solution of the self-consistent loops found on the paper " Polydispersity in curved polymer brushes,
in the strong stretching limit" along with the results.

The design is very human. 

In the folder FILES one can find two other folders one for each of the self-consistent loops corresponding to how they are found in the appendices. 

In "Appendix_F_loop" one can find the c+ code "solver_chain.c++" along with "run.sh" and wolfram notebook, where the last two are not needed and are just there for convenience and demonstration purposes. To run the code one can supply a chain length cumulative distribution that is equally spaced and the first column is $\tilde{N}$ and the second column is the cumulative distribution. It must be in the same directory as the executable. Otherwise one can also open "solver_chain.c++" and explore the already put in distributions. One can also change the parameters used for the program like the use of an adaptive mesh, the amount of points etc. via the parameters found at the beginning of ""solver_chain.c++". All of them are explained in the file in more detail. 

To compile the code run :
```bash
 g++ -Ofast solver_chain.c++ -o out
```
and to run:
```
./out "H" "K" "qread"
```
where "H" and "K" correspond to $H(aN_{o})$ and $K(aN_{o})^2$ respectively while qread can be -1 or 1. -1 Takes in a cnf_yy.dat as an initial guess where the first column is $\tilde{U}$ and ranges from 0 to 1 and the second column is $\tilde{N}$. 1 starts with the initial guess being that of a flat geometry and was used for all of the results.

In "Appendix_G_loop" one can find "from_chend.c++" which is similar to the previous loop and can supply a distribution with "distribution_details.dat" with the first column being $z/(aN_{o}) (\sigma w/a)^{-1/3}$ and the second column being $\epsilon(z) (wN_{o})(\sigma w /a)^{-2/3}$ or generate it interanlly. The program can be compiled similarly with:
```bash
 g++ -Ofast from_chend.c++ -o out
```
and be run:
```bash
./out "H" "K" "qread"
```
where "H" and "K" correspond to $H(aN_{o})(\sigma w /a)^{1/3}$ and $K(aN_{o})^2(\sigma w /a)^{2/3}$ respectively while qread can be -1 or 1. -1 Takes in a cnf_zz.dat as an initial guess where the first column is $\tilde{U}$ and ranges from 0 to 1 and the second column is $z/(aN_{o})(\sigma w /a)^{-1/3}$. 1 starts with the initial guess being that of a flat geometry and was used for all of the results.

## License
Copyright (C) 2024
Marios Giannakou (mgiannak@uni-mainz.de)
Friederike Schmid (friederike.schmid@uni-mainz.de)
Johannes Gutenberg-Universität Mainz, Institute of Physics, Schmid group

You can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation. The GNU General Public License is available at https://www.gnu.org/licenses/.

