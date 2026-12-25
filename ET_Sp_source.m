function [Sor_N2vib_ET, Sor_N2_ET, Sor_N_ET, Sor_N2p_ET, Sor_Np_ET, Sor_e_ET, source] = ET_Sp_source( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np,par_elc_Np,num_Npelc, ...
                                   par_e,numSp)

    Rates=[
            %%%%%%%%%%%%%% N2(i) + N2(j) → N2(M) + N2(N) %%%%%%%%%%%%%%%%%%

            % N2(A) + N2(A) → N2(X) + N2(B) %2010 Starik
            % species                         forward rates                         | backward rates
              1   2   1   2   1   1   1   3    3e-10*1e-6    0       0           2   0    0       0   2;
            % N2(A) + N2(B) → N2(X) + N2(C)
              1   2   1   3   1   1   1   10   4.599e-10*1e-6    0       0       2   0    0       0    2;
              
            % 1992 Kossyi
            % N2(A) + N2(A) → N2(X) + N2(C)
              1   2   1   2   1   1   1   10   5.540e-10    -2.64    0        2   0 0 0 0;

            %%%%%%%%%%%%%% N2(i) + N(j) → N2(M) + N(N) %%%%%%%%%%%%%%%%%%
            % 2001 Capitelli
            % N2(A) + N(S)  → N2(X) + N(P)    
              1   2   2   1   1   1   2   3   1.79e-15        -0.667   0        2   0 0 0 0;

            % 2001 Starikovskaia, 2010 Starik
            % N2(B) + N(S)  → N2(X) + N(P)
              1   3   2   1   1   1   2   3   1.0e-10*1e-6    0        0        2   0 0 0 0;
            % N2(C) + N(S)  → N2(X) + N(P)
              1   10  2   1   1   1   2   3   3.0e-10*1e-6    0        0        2   0 0 0 0]; 



    [Sor_N2vib_ET, Sor_N2_ET, Sor_N_ET, Sor_N2p_ET, Sor_Np_ET, Sor_e_ET, source]=Source_other_source(...
                                   Rates,Ttr,Tv,Te,Ttr, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np,par_elc_Np,num_Npelc, ...
                                   par_e,numSp);

end


