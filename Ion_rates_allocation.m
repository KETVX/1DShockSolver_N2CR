function rates=Ion_rates_allocation(Ttr,Tv_exc,Te,Tc,rate_Matrix, ...
                             E_rec,par_rec,h0_rec,...% reactants
                             E_pro,par_pro,h0_pro, ... ... % products 
                             col1,col2)

    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    NA=6.02214076e23;  kb= 1.380649e-23;
    h = 6.62607e-34;   c = 2.99792458e10; % cm/s 
    massSp=molwSp/NA;
    % rate(i,j,1:4): rate forward parameters for M(i)→M(j) for N2X VPR; 
    % rate(i,j,5): forward rate for M(i)→M(j); rate(i,j,6): backward rate for M(i)→M(j)
    rates=zeros(size(E_rec,1),length(E_pro(:,1)),6); % (i,j):rate for M(i→j)
    eVtoJ=1.60217662e-19; % 1 eV

    switch col1
        case {'N2'}
            mass_rec=massSp(1);
            thres_Ion=15.58*eVtoJ;

        case {'N'}
            mass_rec=massSp(2);
            thres_Ion=14.534*eVtoJ;
    end
    switch col2
        case {'N2'}
            mass_col=massSp(1);
        case {'N'}
            mass_col=massSp(2);
        case {'e'}
            mass_col=massSp(5);
    end


    collision=[col1 col2];
    for i=1: size(E_rec,1) %reactant
        for j=1: size(E_pro,1) %product
            % find the forward rates in matrix
            kfcount=0;
            for rowkf=1:size(rate_Matrix,1)
                if (rate_Matrix(rowkf,1)==i && rate_Matrix(rowkf,2)==j)
                    kfcount=1;
                    break;
                else
                    kfcount=0;
                end
            end
            if i==28
                a=1;
            end
            if kfcount==1 % if forward rates are availiable
                rates(i,j,1:4)=rate_Matrix(rowkf,3:6);
                rates(i,j,5)= Ratecoe(Tc,rate_Matrix(rowkf,3),rate_Matrix(rowkf,4),rate_Matrix(rowkf,5),rate_Matrix(rowkf,6));
            else

                switch collision
                    case {'N2N2','N2N'} % 2014 Annaloro analytical expression for rates not included in the papers (Eq.7)
                            WejN2p   =  E_rec(i,9)*c*h;
                            Ev_rec=(1./(exp(WejN2p/kb/Tv_exc)-1)).*WejN2p;        
                            rates(i,j,5)= Annaloro14_MleHIE(Ttr, ...% mass, energy, quantum numbers
                                          mass_rec, E_rec(i,1)+Ev_rec, 1, 1, 1, 1, ...% reactant % optical allow for ionization
                                          mass_col, E_pro(j,1), 0, 1, -1, 1); ... % product 
%                                           mass_rec, 0, 1, 1, ...% reactant % optical allow for ionization
%                                           mass_col, thres_Ion, 0, 1); ... % product 
                            if j>1
                                rates(i,j,5)=0;
                            end

                    case {'N2e'} % 2014 Annaloro analytical expression for rates not included in the papers (Eq.5)  
                            WejN2p   =  E_rec(i,9)*c*h;
                            Ev_rec=(1./(exp(WejN2p/kb/Tv_exc)-1)).*WejN2p;    
                            rates(i,j,5)= Annaloro14_MleEIE(Te, ...% energy, quantum numbers
                                          E_rec(i,1)+Ev_rec, 1, 1, 1, 1, ...  % reactant  % optical allow for ionization
                                          E_pro(j,1), 0, 1, -1, 1); ... % product
%                                           0, 1, 1, ...  % reactant  % optical allow for ionization
%                                           thres_Ion, 0, 1); ... % product
                            if kfcount==0
                                rates(i,j,5)=0;
                            end

                    case {'NN2', 'NN'} % 2014 analytical expression for rates not included in the papers (Eq.8)
                            rates(i,j,5)= Annaloro14_AtmHIE(Ttr, ...% mass, energy,
                                            mass_rec, mass_col, E_pro(j,1)-E_rec(i,1)); ... % product
%                                           mass_rec, mass_col, thres_Ion); ... % product
                            if j>1
                                rates(i,j,5)=0;
                            end

                    case{'Ne'}  % 2017 Panesi Eq.(1)
                            if j==1
                                rates(i,j,5)=Annaloro14_AtmEII(Te,E_rec(i,1),E_pro(j,1));   
%                             Panesi09_AtmEIE(Te, ...% energy, quantum numbers
%                                          E_rec(i,1), 1, -1, ... % reactant % optical allow for ionization
%                                          E_pro(1,1), 0, -1); ... % product 
                            end
                end

            end
%                 if j>1
%                     rates(i,j,5)=0;
%                 end

                react  =[par_rec(i,1) E_rec(i,1) 1];
                product=[par_pro(j,1) E_pro(j,1) 1;
                         par_pro(1,2) E_pro(1,2) 1];

                Keq=Keq_DB(Tc,react,product);

                % If the equilibrium constant is extremelly small, which means 
                % the forward rate is slow comprared with the backward rate, then 
                % the forward reaction can not happen. Threfore, we ignor this
                % reaction since the large backward rate brings divergence
                if Keq<1e-300
                    rates(i,j,5)=0; rates(i,j,6)=0; 
                else
                    rates(i,j,6)=rates(i,j,5)/Keq;
                end
%                 rates(i,j,6)=rates(i,j,5)/Keq;

                if rates(i,j,5)==0
                    rates(i,j,6)=0; 
                end

        end
    end

end


