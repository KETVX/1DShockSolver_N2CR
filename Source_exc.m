function [Source,Sor_N2vib]=Source_exc(rate_matrix,Ttr,Te,Tc, ...
                            E_exc,    par_exc,    Num_exc,  Sp_exc,h0_exc,... % properties for (de)excitation species
                            E_vib_N2, par_vib_N2, Num_N2vib,...% properties for N2 VPR
                            Num_col,  Sp_col) % properties for the collisional species

    collision=[Sp_exc '_' Sp_col];
    rates=Exc_rates_allocation(Ttr,Te,Tc,E_exc,h0_exc,rate_matrix,par_exc,Sp_exc,Sp_col,collision);
    Source=zeros(size(E_exc,1),1);
    Sor_N2vib=zeros(length(E_vib_N2),1);

    for i=1: size(E_exc,1) %reactant
        for j=i : size(E_exc,1) %product
            if i==j
                continue;
            else
                
                switch collision
                    case {'N2_N2', 'N2_N', 'N2_e'}
                        if i==1 % vibrational redistribution procedure (VRP) for ground stateof N2
                               change=VPR(rates(i,j,:),Ttr,Tc, ...
                                   E_vib_N2,   Num_N2vib,  par_vib_N2, h0_exc, ... % reactant
                                   E_exc(j,1), Num_exc(j), par_exc(j), h0_exc, ... % product
                                   Num_col); % collisional species

                               Sor_N2vib=Sor_N2vib+change;
                               Source(j)=Source(j)-sum(change);
                        else
                            change=(rates(j,i,5)*Num_exc(j)-rates(i,j,5)*Num_exc(i))*Num_col;
                            Source(i)=Source(i)+change;
                            Source(j)=Source(j)-change;
                        end
                    otherwise
                            change=(rates(j,i,5)*Num_exc(j)-rates(i,j,5)*Num_exc(i))*Num_col;
                            Source(i)=Source(i)+change;
                            Source(j)=Source(j)-change;
                end
            end
        end
    end
end
