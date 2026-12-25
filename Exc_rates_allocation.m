function rates=Exc_rates_allocation(Ttr,Te,Tc,E_exc,h0,rate_Matrix,partition,...
                    Sp_exc,Sp_col,collision)
    
    % rate(i,j,1:4): rate forward parameters for M(i→j) for N2X VPR; 
    % rate(i,j,5): forward rate for M(i→j); rate(j,i,5): forward rate for M(i→j)
    rates=zeros(size(E_exc,1),size(E_exc,1),5); 
    NA=6.02214076e23;
    massSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg/particle

    switch Sp_exc
        case {'N2'}
            mass_rec=massSp(1);
        case {'N'}
            mass_rec=massSp(2);
        case {'N2p'}
            mass_rec=massSp(3);
        case {'Np'}
            mass_rec=massSp(4);
        case {'e'}
            mass_rec=massSp(5);
    end
    switch Sp_col
        case {'N2'}
            mass_col=massSp(1);
        case {'N'}
            mass_col=massSp(2);
        case {'N2p'}
            mass_col=massSp(3);
        case {'Np'}
            mass_col=massSp(4);
        case {'e'}
            mass_col=massSp(5);
    end

    for i=1: size(E_exc,1) %reactant
        for j=i+1: size(E_exc,1) %product

            % find the forward rates in matrix
            for rowkf=1:size(rate_Matrix,1)
                if (rate_Matrix(rowkf,1)==i && rate_Matrix(rowkf,2)==j)
                    kfcount=1;
                    break;
                else
                    kfcount=0;
                end
            end

            % find the backward rates in matrix
            for rowkb=1:size(rate_Matrix,1)
                if (rate_Matrix(rowkb,1)==j && rate_Matrix(rowkb,2)==i)
                    kbcount=1;
                    break;
                else
                    kbcount=0;
                end
            end

            if kfcount==1 && kbcount==1 % both rates are availiable
                rates(i,j,1:4)=rate_Matrix(rowkf,3:6);
                rates(i,j,5)= Ratecoe(Tc,rate_Matrix(rowkf,3),rate_Matrix(rowkf,4),rate_Matrix(rowkf,5),rate_Matrix(rowkf,6));
                rates(j,i,1:4)=rate_Matrix(rowkb,3:6);
                rates(j,i,5)= Ratecoe(Tc,rate_Matrix(rowkb,3),rate_Matrix(rowkb,4),rate_Matrix(rowkb,5),rate_Matrix(rowkb,6));

            elseif kfcount==1 % only forward rates are availiable
                rates(i,j,1:4)=rate_Matrix(rowkf,3:6);
                rates(i,j,5)= Ratecoe(Tc,rate_Matrix(rowkf,3),rate_Matrix(rowkf,4),rate_Matrix(rowkf,5),rate_Matrix(rowkf,6));
                react  =[partition(i) E_exc(i,1) 1];
                product=[partition(j) E_exc(j,1) 1];
                rates(j,i,5)=rates(i,j,5)/Keq_DB(Tc,react,product);

            elseif kbcount==1 % only backward rates are availiable
                rates(j,i,1:4)=rate_Matrix(rowkb,3:6);
                rates(j,i,5)= Ratecoe(Tc,rate_Matrix(rowkb,3),rate_Matrix(rowkb,4),rate_Matrix(rowkb,5),rate_Matrix(rowkb,6));
                react  =[partition(i) E_exc(i,1) 1];
                product=[partition(j) E_exc(j,1) 1];
                rates(i,j,5)=rates(j,i,5)*Keq_DB(Tc,react,product);
            else
%             end
%             % no rate is availiable
%             if kfcount~=1 || kbcount~=1 || rate_Matrix(rowkf,3)==0 || rate_Matrix(rowkb,3)==0
                switch collision
                    case {'N2_N2','N2_N','N2p_N2','N2p_N'} % 2014 Annaloro analytical expression for rates not included in the papers (Eq.7)
                        rates(i,j,5)= Annaloro14_MleHIE(Ttr, ...% mass, energy, quantum numbers
                                      mass_rec, E_exc(i,1), E_exc(i,3), E_exc(i,4), E_exc(i,21), E_exc(i,22), ...% reactant
                                      mass_col, E_exc(j,1), E_exc(j,3), E_exc(j,4), E_exc(j,21), E_exc(j,22)); ... % collisional species + product 

                    case {'N2_e','N2p_e'} % 2014 Annaloro analytical expression for rates not included in the papers (Eq.5)  
                        rates(i,j,5)= Annaloro14_MleEIE(Te, ...% mass, energy, quantum numbers
                                      E_exc(i,1), E_exc(i,3), E_exc(i,4), E_exc(i,21), E_exc(i,22), ...  % reactant
                                      E_exc(j,1), E_exc(j,3), E_exc(j,4), E_exc(j,21), E_exc(j,22)); ... % product

%                         if i>1
%                             rates(i,j,5)=0;
%                         end

                    case {'N_N2', 'N_N','Np_N2', 'Np_N'} % 2014 analytical expression for rates not included in the papers (Eq.8)
%                         rates(i,j,5)= Lemal16_AtmHIE(Ttr, ...% mass, energy,
%                                       mass_rec, mass_col,E_exc(j,1)-E_exc(i,1)); % collisional species + product 
%                         if strcmp(collision,'N_N_2nd')==1
%                             continue;
%                         end
                         rates(i,j,5)= Annaloro14_AtmHIE(Ttr, ...% mass, energy,
                                      mass_rec, mass_col,E_exc(j,1)-E_exc(i,1)); % collisional species + product 


                    case{'N_e'}  % 2017 Panesi Eq.(1)
                        rates(i,j,5)=Panesi09_AtmEIE(Te, ...% energy, quantum numbers
                                    E_exc(i,1), E_exc(i,3), E_exc(i,4), E_exc(i,5), ... % reactant
                                    E_exc(j,1), E_exc(j,3), E_exc(j,4), E_exc(j,5)); ... % product     

                    case{'Np_e'}  % 2014 Annaloro Eq.(16, 17, 18)
                        rates(i,j,5)=Annaloro14_AtmEIE(Te, ...% energy, quantum numbers
                                    E_exc(i,1), E_exc(i,3), E_exc(i,4), E_exc(i,5), ... % reactant
                                    E_exc(j,1), E_exc(j,3), E_exc(j,4), E_exc(j,5)); ... % product   
                end

                react  =[partition(i) E_exc(i,1) 1];
                product=[partition(j) E_exc(j,1) 1];
                rates(j,i,5)=rates(i,j,5)/Keq_DB(Tc,react,product);
                if Keq_DB(Tc,react,product)==0
                    rates(j,i,5)=0; 
                    rates(i,j,5)=0;
                end
            end
        end
    end
end