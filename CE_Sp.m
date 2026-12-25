function [Sor_N2vib_CE, Sor_N2_CE, Sor_N_CE, Sor_N2p_CE, Sor_Np_CE, Sor_e_CE] = CE_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,num_Npelc, ...% products
                                   par_e,numSp)
    Rates=[
            %%%%%%%%%%%%%% N2p(i) + N(j)  →   N2(m) + Np(n) %%%%%%%%%%%%%%%%%%

            %%{ 
            %Annaloro's theis
            % N2p(X) + N(S)  →   N2(X) + Np(P)      % 1992 Kossyi (Eq.202)
%               3   1    2   1     1   1   4   1        2.4e-15*1e-6    1.0   0    2   0 0 0 0

            % N2(X) + Np(P)  →   N2p(X) + N(D)      % DunnetKang cm3/mole/s
%               1   1    4   1     3   1   2   2        2.02e11/6.02214e23*1e-6/2   0.81   13000    2   0 0 0 0
            % N2(X) + Np(P)  →   N2p(A) + N(S)      % DunnetKang cm3/mole/s
%               1   1    4   1     3   2   2   1        2.02e11/6.02214e23*1e-6/2    0.81   13000    2   0 0 0 0
            %}

            %%{ 
            %Annaloro's JTHT
            % N2p(X) + N(S)  →   N2(X) + Np(P)      % 1992 Kossyi (Eq.202)
%               3   1   2   1      1   1    4   1      2.4e-15*1e-6    1.0   0    2   0 0 0 0
            % N2p(A) + N(S)  →   N2(X) + Np(P)      % 1992 Kossyi (Eq.202)
%               3   2   2   1      1   1    4   1      2.4e-15*1e-6    1.0   0    2   0 0 0 0
            %}

%             N2(X) + Np(P)  →   N2p(X) + N(S)      % Park cm3/mole/s
              1   1    4   1     3   1   2   1        1.0e12/6.02214e23*1e-6    0.5   12200    2   0 0 0 0
              ];


    [Sor_N2vib_CE, Sor_N2_CE, Sor_N_CE, Sor_N2p_CE, Sor_Np_CE, Sor_e_CE]=Source_other(...
                                   Rates,Ttr,Tv,Te,Ttr, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np,par_elc_Np,num_Npelc, ...
                                   par_e,numSp);

end
