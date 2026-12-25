function rates=Di_rates_allocation(Ttr,Tv,Te,Tc,rate_Matrix, ...
                             E_rec,par_rec,h0_rec,...% reactants
                             E_pro,par_pro,h0_pro, ... ... % products 
                             col1,col2)
 
    h = 6.62607e-34;  % J/HZ
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    c = 2.99792458e10; % cm/s
    Edx=E_rec(1,5);
    % forward rate (i,1); backward rates(i,2); 
    % prodction 1 elc level(i,3); prodction 2 elc level(i,4);
    rates=zeros(size(E_rec,1),4); 
    collision=[col1 col2];

    for i=1: size(E_rec,1) %reactant

        thetav=E_rec(i,9)*c*h/kb;

        re=E_rec(i,6)*1e-10;
        % find the forward rates in matrix, every process should be listed
        % in the rate_Matrix even there is no data, if no data, please give
        % 0 to A
        for rowkf=1:size(rate_Matrix,1)
            if (rate_Matrix(rowkf,1)==i)
                break;
            end
        end

        sta1=rate_Matrix(rowkf,5);
        sta2=rate_Matrix(rowkf,6);
        rates(i,3)=rate_Matrix(rowkf,5);
        rates(i,4)=rate_Matrix(rowkf,6);

        WejN2p   =  E_rec(i,9)*c*h;
        Ev_rec=(1./(exp(WejN2p/kb/Tv)-1)).*WejN2p;
        Ed=E_pro(sta1,1)+E_pro(sta2,2)-E_rec(i,1)-Ev_rec;

        if rate_Matrix(rowkf,2)~=0 
            % find the forward rates
            rates(i,1)= Ratecoe(Tc,rate_Matrix(rowkf,2),rate_Matrix(rowkf,3),rate_Matrix(rowkf,4),rate_Matrix(rowkf,7));

            switch collision

                case {'N2N2','N2N'}
                % 2020 Chaudhry modified Marrone-Treanor model for dissociation rates considering 
%                 vibrational excitation (Physics of plasma Eq.5)
                    rates(i,1) = MMT_MleHID(Tv, Ttr, thetav, Ed, collision, rates(i,1));
%                 rates(i,1)= Ratecoe(sqrt(Ttr*Te),rate_Matrix(rowkf,2),rate_Matrix(rowkf,3),rate_Matrix(rowkf,4),rate_Matrix(rowkf,7));

                % 2014 Annaloro analytical expression for dissociation rates considering 
                % vibrational excitation (Physics of plasma Eq.5)
                case {'N2pN2','N2pN',} 
                    if Ed/kb<60000
                        beta=1.5;
                    else
                        beta=3;
                    end
                    rates(i,1) = Annaloro14_MleHID(Tv, Ttr, thetav, Ed, beta, rates(i,1));
% 
            end

        else   % if no rate is availiable
            switch collision
                case {'N2e','N2pe'} 
                    % 2014 Annaloro analytical expression for rates not included
                    % in the papers (Eq.3)
%                     rates(i,1)= Annaloro14_MleEID(Te, re, E_pro(sta2,2)+E_pro(sta1,2)-E_rec(i), Edx);
                    rates(i,1)= Annaloro14_MleEID(Te, re, Ed, Edx);
%                     Annaloro14_MleEIE(Tc, ...% mass, energy, quantum numbers
%                                   eng_rec_lad(i,1), 1, 1, ...  % reactant
%                                   eng_pro_lad(sta1,1)+eng_pro_lad(sta2,2), 0, 1); ... % product 

            end

            if strcmp(collision,'N2e')==1 && i==1
                %this is already calculation in N2_DVTVe
                rates(i,1)=0;
            end

        end
            react  =[par_rec(i)      E_rec(i,1)         1];
            product=[par_pro(sta1,1) E_pro(sta1,1) 1;
                     par_pro(sta2,2) E_pro(sta2,2) 1];
            
            Keq=Keq_DB(Tc,react,product);
            rates(i,2)=rates(i,1)/Keq;

            % If the equilibrium constant is extremelly small, which means 
            % the forward rate is slow comprared to the backward rate, then 
            % the reaction is nearly not happening. Threfore, we ignor this
            % reaction since the large backward rate brings divergence
%             if Keq<1e-100
%                 rates(i,1)=0; rates(i,2)=0; 
%             else
%                 rates(i,2)=rates(i,1)/Keq;
%             end
            if rates(i,2)>1e100 || rates(i,1)>1e100
               aa=1;
            end
    end

end









