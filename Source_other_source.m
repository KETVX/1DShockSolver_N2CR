function [Sor_N2vib, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e,source]=...
                        Source_other(rates,Ttr,Tv,Te,Tc, ... 
                                     E_vib_N2,par_vib_N2,num_N2vib, ...
                                     E_elc_N2,par_elc_N2,num_N2elc,...
                                     E_elc_N,par_elc_N,num_Nelc,...
                                     E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                     E_elc_Np,par_elc_Np,num_Npelc, ...
                                     par_e,numSp)
    

    Sor_N2vib=zeros(size(E_vib_N2,1),1);
    Sor_N2=zeros(size(E_elc_N2,1),1);
    Sor_N=zeros(size(E_elc_N,1),1);
    Sor_N2p=zeros(size(E_elc_N2p,1),1);
    Sor_Np=zeros(size(E_elc_Np,1),1);
    Sor_e=0;
    source=size(size(rates,1),1);

    for i=1:size(rates,1)

        recSp1=rates(i,1);
        recle1=rates(i,2);

        recSp2=rates(i,3);
        recle2=rates(i,4);

        proSp1=rates(i,5);
        prole1=rates(i,6);

        proSp2=rates(i,7);
        prole2=rates(i,8);

        [num_rec1,par_rec1,E_rec1,hSp_rec1]=findnum(recSp1,recle1, ...
                                   E_elc_N2, par_elc_N2, num_N2elc,...
                                   E_elc_N,  par_elc_N,  num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np, par_elc_Np, num_Npelc, ...
                                   par_e,numSp);
        [num_rec2,par_rec2,E_rec2,hSp_rec2]=findnum(recSp2,recle2,...
                                   E_elc_N2, par_elc_N2, num_N2elc,...
                                   E_elc_N,  par_elc_N,  num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np, par_elc_Np, num_Npelc, ...
                                   par_e,numSp);
        [num_pro1,par_pro1,E_pro1,hSp_pro1]=findnum(proSp1,prole1,...
                                   E_elc_N2, par_elc_N2, num_N2elc,...
                                   E_elc_N,  par_elc_N,  num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np, par_elc_Np, num_Npelc, ...
                                   par_e,numSp);
        [num_pro2,par_pro2,E_pro2,hSp_pro2]=findnum(proSp2,prole2,...
                                   E_elc_N2, par_elc_N2, num_N2elc,...
                                   E_elc_N,  par_elc_N,  num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np, par_elc_Np, num_Npelc, ...
                                   par_e,numSp);

        kf= Ratecoe(Tc,rates(i,9),rates(i,10),rates(i,11),rates(i,12));
        if rates(i,13)==0 % if no backward rate is provided.
            react  =[par_rec1 E_rec1 1;
                     par_rec2 E_rec2 1];
            product=[par_pro1 E_pro1 1;
                     par_pro2 E_pro2 1];
            kback=kf/Keq_DB(Tc,react,product);
        else
            kback=Ratecoe(Tc,rates(i,13),rates(i,14),rates(i,15),rates(i,16));
        end
        
        %% %%%%%%%%%%%% if N2(X) is included in the reaction
        if (recSp1==1 && recle1==1) || (recSp2==1 && recle2==1) ||... 
            (proSp1==1 && prole1==1) || (proSp2==1 && prole2==1)
            % N2(X) is the reactant
            if (recSp1==1 && recle1==1) || (recSp2==1 && recle2==1)
                sig=1; 
                if (recSp1==1 && recle1==1) % the first reactant is N2(X)
                    react  =[par_rec2 E_rec2 num_rec2 hSp_rec2];
                else                        % the second reactant is N2(X)
                    react  =[par_rec1 E_rec1 num_rec1 hSp_rec1];
                end
                product=[par_pro1 E_pro1 num_pro1 hSp_pro1;
                         par_pro2 E_pro2 num_pro2 hSp_pro2];

            else
                % N2(X) is the product
                sig=0; 
                if (proSp1==1 && prole1==1) % the first product is N2(X)
                    product  =[par_pro2 E_pro2 num_pro2 hSp_pro2];
                else                        % the second product is N2(X)
                    product  =[par_pro1 E_pro1 num_pro1 hSp_pro1];
                end
                react=[par_rec1 E_rec1 num_rec1 hSp_rec1;
                       par_rec2 E_rec2 num_rec2 hSp_rec2];

            end
            change=VPR_other([rates(i,9:12) kf],Tc, ...
                        E_vib_N2,num_N2vib,par_vib_N2, ... % reactant
                        react(:,1),react(:,2),react(:,3),react(:,4), ... % reactant
                        product(:,1),product(:,2),product(:,3),product(:,4), ... % product 
                        sig); % collisional species
            ChangAll=sum(change);
            source(i)=ChangAll;

            % N2(X) is the reactant
            if (recSp1==1 && recle1==1) || (recSp2==1 && recle2==1) % N2 (X) is the reactant
                Sor_N2vib=Sor_N2vib+change;
                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(recSp2,recle2,ChangAll,1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
    
                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(proSp1,prole1,ChangAll,-1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
    
                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(proSp2,prole2,ChangAll,-1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
            % N2(X) is the product
            else 
                Sor_N2vib=Sor_N2vib-change;
                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(recSp1,recle1,ChangAll,1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
    
                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(recSp2,recle2,ChangAll,1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);

                [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(proSp2,prole2,ChangAll,-1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
            end

        %% %%%%%%%%%%%% if N2(X) is notincluded in the reactant
        else 
            change=kback*num_pro1*num_pro2-kf*num_rec1*num_rec2;
            source(i)=change;
            % for reactants
            [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(recSp1,recle1,change,1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
    
            [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(recSp2,recle2,change,1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
            % for products
            [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(proSp1,prole1,change,-1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
    
            [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                    calSource(proSp2,prole2,change,-1, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e);
  
        end
    end
end


function [num,par,E,h0]=findnum(Spe,level, ...
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np,par_elc_Np,num_Npelc, ...
                                   par_e,numSp)
    NA=6.02214076e23;    
    h0Sp=[0; 472440; 1881903; 1509509; 0]./NA; % T=298K, P=1atm J/mol to J/particle ,

    if Spe==1
        num=num_N2elc(level);
        par=par_elc_N2(level);
        E=E_elc_N2(level);
        h0=h0Sp(1);
    elseif Spe==2
            num=num_Nelc(level);
            par=par_elc_N(level);
            E=E_elc_N(level);
            h0=h0Sp(2);
    elseif Spe==3
            num=num_N2pelc(level);
            par=par_elc_N2p(level);
            E=E_elc_N2p(level);
            h0=h0Sp(3);
    elseif Spe==4
            num=num_Npelc(level);
            par=par_elc_Np(level);
            E=E_elc_Np(level);
            h0=h0Sp(4);
    elseif Spe==5
            num=numSp(5);
            par=par_e;
            E=0;
            h0=h0Sp(5);
    end
end


function [Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e]=...
                calSource(Spe,level,change,multi, Sor_N2, Sor_N, Sor_N2p, Sor_Np, Sor_e)
    if Spe==1
            Sor_N2(level)=Sor_N2(level)+multi*change;
    elseif Spe==2
            Sor_N(level)=Sor_N(level)+multi*change;
    elseif Spe==3
            Sor_N2p(level)=Sor_N2p(level)+multi*change;
    elseif Spe==4
            Sor_Np(level)=Sor_Np(level)+multi*change;
    elseif Spe==5
            Sor_e=Sor_e+multi*change;
    end
end


