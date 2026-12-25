% for X(A,v) → X(B)
function Sor_N2vib=VPR(coe,Ttr,Tc, ...
    E_vib_N2,num_N2vib,par_vib_N2,  h0_rec,...
    E_pro,   num_pro,  par_pro,     h0_pro, ...
    numcoll)
    % proposed in 2014 Annaloro, detailed in 2023 Pereira
%     h = 6.62607e-34; % J/K
    kb= 1.380649e-23; % J⋅K^−1
    Ladders=length(num_N2vib);
    A=coe(1);n=coe(2);Td=coe(3);code=coe(4);
    if A==0
        A=coe(5);
    end

    Q_vib=exp(-(E_vib_N2(:,1)-E_vib_N2(1,1))/kb/Ttr);
    Zv=sum(Q_vib);
    num_frac=Q_vib./Zv;
%     num_frac=1;
    %%%%%%%%%%%%%%%%%%%% forward rates%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    deltaEv=E_vib_N2(:,1)-sum(E_pro); %!!!!!! Erec-Epro

    Emax=max(abs(deltaEv));
    E_n=deltaEv; E_p=deltaEv;
    
    for i=1: length(deltaEv)
        if deltaEv(i)<0
            E_p(i)=Emax;
        else
            E_n(i)=Emax;
        end
    end

    deltaEv_n_min=min(abs(E_n));
    deltaEv_p_min=min(abs(E_p));

    H_Ev_n=zeros(Ladders,1);
    H_Ev_p=zeros(Ladders,1);
    for i=1:length(deltaEv)
        if deltaEv(i)>0
            H_Ev_n(i)=0;
            H_Ev_p(i)=1;
        else
            H_Ev_n(i)=1;
            H_Ev_p(i)=0;
        end
    end

    count=abs(deltaEv)./deltaEv_n_min.*exp(deltaEv/kb/Tc).*H_Ev_n+...
        deltaEv_p_min./abs(deltaEv).*H_Ev_p;

    if H_Ev_n==0 % all the vib specific rates are superelastic
        count=deltaEv_p_min./abs(deltaEv).*H_Ev_p;
    end
    % 
    B=A*exp(-Td/Tc)/sum(count)./num_frac;
    Av=B.*(abs(deltaEv)./deltaEv_n_min.*H_Ev_n+deltaEv_p_min./abs(deltaEv).*H_Ev_p);
    Eav=-deltaEv.*H_Ev_n;
    Tdv=Eav/kb;
    kf=Ratecoe(Tc,Av,n,Tdv,code);

    %%%%%%%%%%%%%%%%%%%%%%% backward rates %%%%%%%%%%%%%%%%%%%%%%%%%%
    kback=zeros(Ladders,1);
    % partition, energy, stoichiometric
    column=zeros(size(par_pro,1),1);
    column(:)=1;
    for i=1:Ladders
        react  =[par_vib_N2    E_vib_N2(i,1)  1];
        product=[par_pro       E_pro        column];

        Keq=Keq_DB(Tc,react,product);
        % If the equilibrium constant is extremelly small, which means 
        % the forward rate is slow comprared with the backward rate, then 
        % the reaction is nearly not happening. Threfore, we ignor this
        % reaction since the large backward rate brings divergence
        if Keq==0
            kf(i)=0; kback(i)=0; 
        else
            kback(i)=kf(i)/Keq;
        end
%         kback(i)=kf(i)/Keq_DB(Tc,react,product);
    end



    numpro=cumprod(num_pro);
    Sor_N2vib=(kback.*numpro(size(numpro,1))-kf.*num_N2vib).*numcoll;

end

