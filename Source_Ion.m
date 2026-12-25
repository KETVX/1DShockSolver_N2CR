function [Source_N2vib,Source_rec,Source_pro1,Source_proe]=Source_Ion(Ttr,Tv_exc,Te,Tc,rate_Matrix,...
                           E_vib_N2,par_vib_N2,num_N2vib,...% properties for N2 VPR
                           E_rec,par_rec,num_rec,h0_rec,... % properties for reactants
                           E_pro,par_pro,num_pro,h0_pro,... % properties for reactants
                           num_col,col1,col2) % properties for the collisional species
    
    collision=[col1 '_' col2];
    rates=Ion_rates_allocation(Ttr,Tv_exc,Te,Tc,rate_Matrix, ...
                             E_rec,par_rec,h0_rec,...% reactants
                             E_pro,par_pro,h0_pro, ... ... % products 
                             col1,col2);
    Source_rec=zeros(size(E_rec,1),1);
    Source_pro1=zeros(size(E_pro(:,1),1),1);
    Source_proe=0;
    Source_N2vib=zeros(length(E_vib_N2),1);

    for i=1: size(E_rec,1) %reactant
        for j=1: length(E_pro(:,1)) %product

            if rates(i,j,:)==0
                continue;
            end
            par_prod=[par_pro(j,1); par_pro(1,2)];
            E_prod=[E_pro(j,1); 0];
            num_prod=[num_pro(j,1); num_pro(1,2)];
            numpro=cumprod(num_prod);
            switch collision
                case {'N2_N2', 'N2_N', 'N2_e'}
                    if i==1 % vibrational redistribution procedure (VRP) for ground stateof N2
                        change=VPR(rates(i,j,:),Ttr,Tc, ...
                            E_vib_N2,num_N2vib,par_vib_N2,h0_rec, ... % reactant
                            E_prod,  num_prod, par_prod,  h0_pro, ... % product
                            num_col); % collisional species

                            Source_N2vib=Source_N2vib+change;
                            Source_pro1(j)=Source_pro1(j)-sum(change);
                            Source_proe=Source_proe-sum(change);
                    else
                        change=(rates(i,j,6)*numpro(size(numpro,1))-rates(i,j,5)*num_rec(i))*num_col;
                        Source_rec(i) = Source_rec(i)+change;
                        Source_pro1(j)= Source_pro1(j)-change;
                        Source_proe   = Source_proe-change;
                    end

                otherwise
                        change=(rates(i,j,6)*numpro(size(numpro,1))-rates(i,j,5)*num_rec(i))*num_col;
                        Source_rec(i) = Source_rec(i)+change;
                        Source_pro1(j)= Source_pro1(j)-change;
                        Source_proe   = Source_proe-change;
            end
        end
    end
end