## Water and Hydrate by Molecular Dynamics TIP5P Simulation ##

We are studying the microwave heating of water and ice by means of the molecular dynamics TIP5P model (with if_xyz2=.true.), and that of the methane hydrate by the same code (with if_xyz1=.true.).

The five-point molecules for water are used known as the TIP5P-Ewald model. A four-water molecule is specified to calculate positive two hydrogens q_H= 0.241e and negative two hydrogens q_L= -0.241e with e the electron charge. The fifth oxygen atom called the dummy site q_O=0 is to correlate with adjacent molecules using the Lennard-Jones potential Psi(r)= eps_A/r^12 -eps_B /r^6 (Ref. 1).

This is the second generation code against the first one of 3-point SPC/E shake/rattle algorithm to study the microwave heating of water and ice (JCP, 2007, Ref. 2). The new results by the 5-body rotation coordinate system and TIP5P-Ewald model are shown below and the PDF in the arXiv Library: https://arxiv.org/abs/2311.01182 (2023).

The fortran code with MPI is given in the file @p3mtip5p07a.f03 with additional files as
param_tip5D07a.h, TIP507_config.start0, and initial coordinates 1cx666a.exyz and quaternions 1cx666a.q. Its description of the code is shown at README.md and also PDF documents of this repository. The latter documents are "Water_TIP5P_Simulation.pdf" for numerical coding, and for the physics simulation run by "Water_and_hydrate_molecules_by_TIP5P_code.pdf". The freezing ice state by microwaves, which is our theory discovery in JCP 2007 mentioned above, remains basically the same due to the structure of six-membered ice !

Methane hydrate is simulated by switching to if_xyz1=.true. of the TIP5P code, like with the SPC/E code (Ref. 3). We need the initial coordinate file mh3.exyz and quaternions mh3.q. It runs up to t= 1.7 x 10^(-8) s with E_x = 3. x 10^7 V/cm, which is terminated suddenly due to collapse of methane hydrate. Energies and scatter plots of molecules, the distribution of cosine's in the x-direction are shown in the PDF file "MDTip5pWater-7.pdf", the new version at https://arxiv.org/abs/2311.01182v7 (2024).

As natural resources, however, the methanes are 60 times environmentally more hazardous materials than carbon dioxide. Methane hydrates that will be mined and then burnt in air should be confined again back to the deep interior of the earth.

### Procedure of Water Molecules by 5-Points Method ###

A. Five sites are oxygen (O), hydrogen 1 and 2 (H), and hydrogen virtual L sites (L). Their charges are 0, 0.241e, 0.241e, -0.241e and -0.241e, respectively. The L1 and L2 are called the dummy sites which have null masses.

B. Separate {\bf R}{j}, {\bf V}{j} and {\bf r}{i} for water with i=1-N, j=1-N/5 molecules, and {\bf s}{i}= (x_{i},y_{i},z_{i}) means for the three sites. The separation is done at the starting step only, once determined at t=0, they are constant in time.

C. The half time step is first executed for a predictor step, and the full time step is made for the three sites of k=1-3, and the L sites are also calculated by algebraic operation.

D. Before the end of one step, the forces are calculated at {\bf r}{i}= {\bf R}{j} +A^(-1){\bf s} with the three sites.
, and the L sites are also calculated by algebraic operation.

E. After correction of quaternions, go to the beginning of the cycle. The leap-frog method is used for the plasmas and waters.

### Each Step of Molecular Dynamics ###

Each step of molecular dynamics simulation consists of translation (step 1), rotation (steps 2-4), 
and adding to the fields (steps 5-8). The step 0 is made only initially. 

0. Read the positions (x,y,z){i=1,N}, and quaternions (e0,e1,e2,e3){j=1,N/5} from the file by 'read(30) e0,e1,e2,e3'.

1. Summation of five sites of water and make advance in time, 'd{\bf V}{j}/dt=\sum{k=1,5} {\bf F}{k}/m{j}, d{\bf R}{j}/dt={\bf V}{j}' for each of the translation motion.

2. For the rotation motion 'd{\bf L}{j}/dt=\sum{k=1}^{5} (yr_{i}F_{i}^z-zr_{i}F_{i}^y, zr_{i}F_{i}^x-xr_{i}F_{i}^z, xr_{i}F_{i}^y-yr_{i}F_{i}^x)',  where xr_{i}=x_{i}-XC, yr_{i}=y_{i}-YC, zr_{i}=z_{i}-ZC, (XC,YC,ZC) are the gravity center of the molecule, and F_x, F_y, F_z stand for the x,y,z direction of forces. The summation over each molecule is made over the five sites.

3. 'omega_{j}=(A_{alpha,1)L_{x}+A_{alpha,2)L_{y}+A_{alpha,3)L_{z})/Im_{j,alpha}', for A_{alpha,1}, A_{alpha,2}, A_{alpha,3} and inertia moments Im_{j,alpha} and the directions alpha=x,y,z.

4. 'd{\bf q}{j}/dt =(1/2)Q(e0,e1,e2,e3)(omega{j,x),omega_{j,y),omega_{j,z),0), d{\bf q}_{j}/dt of Q and omega's have four components found in Goldstein's book.

5. Get a new rotation matrix A_{alpha,beta}(e0,e1,e2,e3) in p.205 of Goldstein's book.

6. x_{i}= X_{j} +(A_{11}xr_{i}+A_{21}yr_{i}+A_{31}zr_{i}, y_{i}= Y_{j} +(A_{12}xr_{i}+A_{22}yr_{i}+A_{32}zr_{i}, z_{i}= Z_{j} +(A_{13}xr_{i}+A_{23}yr_{i}+A_{33}zr_{i}, where the three components are (xr,yr,zr){i}=(A{11}(x_{i}-XC)+A_{12}(y_{i}-YC)+A_{13}(z_{i}-ZC), A_{21}(x_{i}-XC)+A_{22}(y_{i}-YC)+A_{23}(z_{i}-ZC), A_{31}(x_{i}-XC)+A_{32}(y_{i}-YC)+A_{33}*(z_{i}-ZC)), and the position {\bf R}_{j}. The dummy sites are calculated by algebraic vector operation.

7. Forces by Coulombic interactions and Lennard-Jones potentials are calculated using five sites.
This is the most time consuming part of the TIP5P code.

8. The correction and normalization by quaternions are made in every 10-step interval. 
Then, go to the next time step as step 1.

Note that the choice of a time step is important. For TIP5P case, it may be dt=0.025, else 
the code is inaccurate or/and goes overflow.


### The Lennard-Jones Potential ###

With the Coulombic interactions, the Lennard-Jones 12-6 potential is adopted,
A=3.85x10^(-8) erg Ang^(12), B=4.36x10^(-11) erg Ang^(6) for TIP5P-Ewald sum's case, 
and A=4.17x10^(-8) erg Ang^(12), B=4.24x10^(-11) erg Ang^(6) for TIP4P.

Other parameters are: r(OH)=0.9572 Ang, Delta(HOH)=104.52 Ang. r(OM)=0.15 Ang is used 
for the TIP4P case, where the equipartition line of the virtual M sites is on the plane 
that equally separates the HOH angle. 

The A_{ij} and e0,e1,e2,e3(i) equations are written in PDF, "Water_TIP5P_Simulation.pdf".

### To Start a Run ###

To start a simulation of water cluster with the TIP5P code, the adjacent 4x4 hydrogen pairs are summed  
electrostatically, and oxygen pairs are coupled by TIP5P Lennard-Jones potentials.

1. To get an initial state, we make the size of at least a 6x6x6 water cluster for numerical stability.
Short-range Coulombic and long-range forces are best separated for interactions, where the short-range 
forces are made to be spatially dumped.

2. Around a given temperature, a dryrun is executed at least for 5 periods that is 10^(-9) seconds.
The long dryrun of a simulation is very important !!

3. Then, we may be ready to apply the electric field E_x= E_0*sin(omega*time) in the x-direction to excite the 
electric dipole interactions of water. For the moment, we give the electric field 10 GHz where 
the electric field E_0 and electric dipole p_0 are of the order of 5x10^(-3) eV.

### To Obtain the Initial Equilibrium for 298 K ###

To give uniform random noises to molecules, an equilibration takes extremely a long time of periods. Thus, we try to use salt ions where 6x6x6 water clusters are fully strengthened with 64 Na(+) and 64 Cl(-) ions at t=1000, and waited by t=1700.
Then, the salt ions are gradually removed by t=4700, and only water molecules are continued at least for 5 periods of t=50,000 before the real simulation run is started. The simulation run is shown in the next section in the PDF document with color pictures, "Molecular_Dynamics_Simulation_of_Water_and_Ice_by_TIP5P_Code.pdf".

### Figures of Simulation by TIP5P Code ###

Molecular dynamics simulation of water and ice are shown using the TIP5P code, and the current file is "Water_and_ice_by_TIP5P_code.pdf" in this repository.

Figures in the color PDF file are water and ice states that include the energy of molecules, 3-dimensional scatter plots, pair distribution functions of oxygen and hydrogen atoms, and cosine distribution functions in the x-direction.

Generally speaking, water is heated by microwaves where its heating efficiency is highest at 0 Celsius. Below 273 K, however, ice is frozen and not heated by the electric field.


### References ### 

1. Classical Mechanics, H. Goldstein, C. Poolee, J. Safko, 3rd Edition, Pearson Education Inc., England (2003); 
古典力学，吉岡書店 (2006).

2. M.Tanaka and M.Sato, Microwave heating of water, ice and saline solution: Molecular dynamics study, J.Chem.Phys., 126, 034509 1-9 (2007).

3. M. Tanaka, M. Sato, S. Nakatani, Microwave heating and collapse of methane hydrate by molecular dynamics simulations, arXiv:1909.01024, Cornell University, USA (2019).

4. M. Matsumoto, T. Yagasaki, and H. Tanaka,"GenIce: Hydrogen-Disordered Ice Generator", J. Comput. Chem. 39, 61-64 (2017).

5. M. Tanaka, Molecular dynamics simulation of methane hydrate by means of the TIP5P-Ewald model, https://arxiv.org/abs/2311.01182, Cornell University Library, USA (2023).

