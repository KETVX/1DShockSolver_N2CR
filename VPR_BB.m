function kf=VPR_BB(Aesc,Tc, ...
    vib_lad_N2,num_N2vib,E_pro)
    % proposed in 2014 Annaloro, detailed in 2023 Pereira
%     h = 6.62607e-34; % J/K
    kb= 1.380649e-23; % J⋅K^−1
    Ladders=length(num_N2vib);

    %%%%%%%%%%%%%%%%%%%% forward rates%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    deltaEv=vib_lad_N2(:,1)-E_pro;
%     deltaEv=E_pro-vib_lad_N2(:,1);
    Td=0;n=0;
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
    B=Aesc*exp(-Td/Tc)/sum(count);
    Aesc_vib=B.*(abs(deltaEv)./deltaEv_n_min.*H_Ev_n+deltaEv_p_min./abs(deltaEv).*H_Ev_p);
    Eav=-deltaEv.*H_Ev_n;
    Tdv=Eav/kb;
    kf=Ratecoe(Tc,Aesc_vib,n,Tdv,2);
    


end


