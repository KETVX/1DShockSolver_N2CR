function [Tv_N2X, T_elc_avg, T_N2exclev, T_N2pexclev]=get_Temp_avg(Ttr,Tv_N2X,T_elc,Tv_exc,Te, ...
                    vib_lad_N2X,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
                    Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc)
    NA=6.02214076e23; kb=1.3806488e-23;% J/K
    c = 2.99792458e10; % cm/s     
    h = 6.62607e-34;  % J/HZ

%%%%%%%%%%%%%%%%%%%%%%%%%vibrational temperature %%%%%%%%%%%%%%%%%%%%%
    vib_lad_N2=vib_lad_N2X(:,1);
    vib_lad_N2=vib_lad_N2./NA;
    Ev_N2X_avg=sum(Mol_N2vib.*vib_lad_N2)./sum(Mol_N2vib);
    
%     Tvib=500;
    Ev_N2X_Tv=sum(vib_lad_N2.*exp(-(vib_lad_N2-vib_lad_N2(1))/kb/Tv_N2X))/sum(exp(-vib_lad_N2/kb/Tv_N2X));

    while abs(Ev_N2X_avg-Ev_N2X_Tv)/Ev_N2X_avg>1e-10
        error=Ev_N2X_avg-Ev_N2X_Tv;
        Tv_N2Xp=Tv_N2X+Tv_N2X*0.001;
        Ev_N2X_Tvp=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tv_N2Xp))/sum(exp(-vib_lad_N2/kb/Tv_N2Xp));
        errornew=Ev_N2X_avg-Ev_N2X_Tvp;
        dedTv=(errornew-error)/(Tv_N2X*0.001);
        Tv_N2X=Tv_N2X-1e-2*error/dedTv;
        Ev_N2X_Tv=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tv_N2X))/sum(exp(-vib_lad_N2./kb/Tv_N2X));
        if Tv_N2X>10000000
            a=11;
        end
    end


%%%%%%%%%%%%%%%%%%%%%%%%% N2 Electronic temperature %%%%%%%%%%%%%%%%%%%%%

    Ev_N2X=Ev_N2X_avg;
%     Ev_N2EXC=zeros(size(elc_lad_N2,1),1);
%     for i=1:size(elc_lad_N2,1)  % Dunham
%         vmax=elc_lad_N2(i,7);
%         Y=[elc_lad_N2(i,9); elc_lad_N2(i,10); elc_lad_N2(i,11); elc_lad_N2(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2=exp(-Ev./kb/Tv_exc);
%         Qvib_total=sum(exp(-Ev./kb/Tv_exc));
%         Ev_N2EXC(i)=sum(Ev.*Qvib_N2/Qvib_total); % J/m3
%     end
    epsv_N2 = elc_lad_N2(:,9).*c.*h;
    Ev_N2EXC = epsv_N2 ./ ...
           (exp(epsv_N2./(kb*Tv_exc))-1);
    Ev_N2EXC(1)=Ev_N2X;
    E_N2=elc_lad_N2(:,1)./NA+Ev_N2EXC;
    Telc=T_elc(1);
    Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,T_elc(1),vib_lad_N2.*NA,elc_lad_N2,'N2_electronic');

    Eelc_N2_Telc=sum(Distb.*E_N2);
    EeLc_N2_avg=sum(Mol_N2elc./sum(Mol_N2elc).*E_N2);

    while abs(EeLc_N2_avg-Eelc_N2_Telc)/EeLc_N2_avg>1e-10
        error=EeLc_N2_avg-Eelc_N2_Telc;
        Telcp=Telc+0.1;
        Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Telcp,vib_lad_N2.*NA,elc_lad_N2,'N2_electronic');
        EeLc_N2_Tvp=sum(Distb.*E_N2);
        errornew=EeLc_N2_avg-EeLc_N2_Tvp;
        dedTv=(errornew-error)/(0.1);
        if errornew-error==0
            dedTv=-error;
        end
        if abs(error/dedTv)>1e4
            error=dedTv*abs(error/dedTv)/(error/dedTv);
        end
        Telc=Telc-error/dedTv;
        Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Telc,vib_lad_N2.*NA,elc_lad_N2,'N2_electronic');
        Eelc_N2_Telc=sum(Distb.*E_N2);
        if Telc>10000000
            a=11;
        end
    end
    T_elc_avg(1)=Telc;

    Be=elc_lad_N2(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
%     Qvib=zeros(size(elc_lad_N2,1),1);
%     for i=1:size(elc_lad_N2,1)
%         vmax=elc_lad_N2(i,7);
%         Y=[elc_lad_N2(i,9); elc_lad_N2(i,10); elc_lad_N2(i,11); elc_lad_N2(i,12)];
%         Ev=cal_Ev(Y,vmax);
%         Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
%     end

    thetav_N2=elc_lad_N2(:,9).*c.*h./kb;
    Qvib=1./(1-exp(-thetav_N2./Tv_exc));
    Qvib(1)=sum(exp(-(vib_lad_N2(:,1))./kb/Tv_N2X));
    Qvibronic=elc_lad_N2(:,2).*Qvib.*Qrot;
    T_N2exclev=-(elc_lad_N2(1,1)-elc_lad_N2(:,1))./NA./(kb*log(Qvibronic./Qvibronic(1)*Mol_N2elc(1)./Mol_N2elc));
    T_N2exclev(1)=0;

%%%%%%%%%%%%%%%%%%%%%%%%% N Electronic temperature %%%%%%%%%%%%%%%%%%%%%
    elc_lad_N(:,1)=elc_lad_N(:,1)./NA;
    Eelc_N_avg=sum(Mol_Nelc.*elc_lad_N(:,1))./sum(Mol_Nelc);
    Telc=T_elc(2);
    Qe=elc_lad_N(:,2).*exp(-elc_lad_N(:,1)./kb./Telc);
    molf=Qe./sum(Qe);
    Eelc_N_Telc=sum(molf.*elc_lad_N(:,1));

    while abs(Eelc_N_avg-Eelc_N_Telc)/Eelc_N_avg>1e-10
        error=Eelc_N_avg-Eelc_N_Telc;
        Telcp=Telc+Telc*0.001;
        Qe=elc_lad_N(:,2).*exp(-elc_lad_N(:,1)./kb./Telcp);
        molf=Qe./sum(Qe);
        Eelc_N_Telcp=sum(molf.*elc_lad_N(:,1));

        errornew=Eelc_N_avg-Eelc_N_Telcp;
        dedTv=(errornew-error)/(Telc*0.001);
        if errornew-error==0
            dedTv=-error;
        end
        if abs(error/dedTv)>2e4
            error=dedTv*abs(error/dedTv)/(error/dedTv);
        end
        Telc=Telc-error/dedTv;

        Qe=elc_lad_N(:,2).*exp(-elc_lad_N(:,1)./kb./Telc);
        molf=Qe./sum(Qe);
        Eelc_N_Telc=sum(molf.*elc_lad_N(:,1));
        if Telc>10000000
            a=11;
        end
    end
    T_elc_avg(2)=Telc;

%%%%%%%%%%%%%%%%%%%%%%%%% N2+ Electronic temperature %%%%%%%%%%%%%%%%%%%%%

%     Ev_N2pEXC=zeros(size(elc_lad_N2p,1),1);
%     for i=1:size(elc_lad_N2p,1)
%         vmax=elc_lad_N2p(i,7);
%         Y=[elc_lad_N2p(i,9); elc_lad_N2p(i,10); elc_lad_N2p(i,11); elc_lad_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2p=exp(-Ev./kb/Tv_exc);
%         Qvib_total=sum(exp(-Ev./kb/Tv_exc));
%         Ev_N2pEXC(i)=sum(Ev.*Qvib_N2p/Qvib_total); % J/m3
%     end
    epsv_N2p = elc_lad_N2p(:,9).*c.*h;
    Ev_N2pEXC = epsv_N2p ./ ...
           (exp(epsv_N2p./(kb*Tv_exc))-1);
    E_N2p=elc_lad_N2p(:,1)./NA+Ev_N2pEXC;
    Telc=T_elc(3);
    Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,T_elc(3),vib_lad_N2.*NA,elc_lad_N2p,'N2p_electronic');

    Eelc_N2p_Telc=sum(Distb.*E_N2p);
    EeLc_N2p_avg=sum(Mol_N2pelc./sum(Mol_N2pelc).*E_N2p);
    if sum(Mol_N2pelc)==0
        Telc=T_elc(1); % skip the first step
    else
        Tlow=1;
        Thigh=max([T_elc(3), T_elc(1), Te, Tv_N2X, 300]);
        Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Tlow,vib_lad_N2.*NA,elc_lad_N2p,'N2p_electronic');
        Elow=sum(Distb.*E_N2p);
        Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Thigh,vib_lad_N2.*NA,elc_lad_N2p,'N2p_electronic');
        Ehigh=sum(Distb.*E_N2p);

        while Ehigh<EeLc_N2p_avg && Thigh<1e7
            Thigh=Thigh*2;
            Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Thigh,vib_lad_N2.*NA,elc_lad_N2p,'N2p_electronic');
            Ehigh=sum(Distb.*E_N2p);
        end

        if EeLc_N2p_avg<=Elow
            Telc=Tlow;
        elseif Ehigh<EeLc_N2p_avg
            Telc=Thigh;
        else
            for iter=1:80
                Telc=0.5*(Tlow+Thigh);
                Distb=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_N2X,Telc,vib_lad_N2.*NA,elc_lad_N2p,'N2p_electronic');
                Eelc_N2p_Telc=sum(Distb.*E_N2p);
                if abs(EeLc_N2p_avg-Eelc_N2p_Telc)/max(abs(EeLc_N2p_avg),eps)<1e-10
                    break;
                elseif Eelc_N2p_Telc<EeLc_N2p_avg
                    Tlow=Telc;
                else
                    Thigh=Telc;
                end
            end
        end
    end
    T_elc_avg(3)=Telc;

    Be=elc_lad_N2p(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
%     Qvib=zeros(size(elc_lad_N2p,1),1);
%     for i=1:size(elc_lad_N2p,1)
%         vmax=elc_lad_N2p(i,7);
%         Y=[elc_lad_N2p(i,9); elc_lad_N2p(i,10); elc_lad_N2p(i,11); elc_lad_N2p(i,12)];
%         Ev=cal_Ev(Y,vmax);
%         Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
%     end
    thetav_N2p=elc_lad_N2p(:,9).*c.*h./kb;
    Qvib=1./(1-exp(-thetav_N2p./Tv_exc));
    Qvibronic=elc_lad_N2p(:,2).*Qvib.*Qrot;
    T_N2pexclev=-(elc_lad_N2p(1,1)-elc_lad_N2p(:,1))./NA./(kb*log(Qvibronic./Qvibronic(1)*Mol_N2pelc(1)./Mol_N2pelc));
    T_N2pexclev(1)=0;

%%%%%%%%%%%%%%%%%%%%%%%%% N+ Electronic temperature %%%%%%%%%%%%%%%%%%%%%
    elc_lad_Np(:,1)=elc_lad_Np(:,1)./NA;
    Eelc_Np_avg=sum(Mol_Npelc.*elc_lad_Np(:,1))./sum(Mol_Npelc);
    Telc=T_elc(4);
    Qe=elc_lad_Np(:,2).*exp(-elc_lad_Np(:,1)./kb./Telc);
    molf=Qe./sum(Qe);
    Eelc_Np_Telc=sum(molf.*elc_lad_Np(:,1));

    while abs(Eelc_Np_avg-Eelc_Np_Telc)/Eelc_Np_avg>1e-10
        error=Eelc_Np_avg-Eelc_Np_Telc;
        Telcp=Telc+Telc*0.001;
        Qe=elc_lad_Np(:,2).*exp(-elc_lad_Np(:,1)./kb./Telcp);
        molf=Qe./sum(Qe);
        Eelc_Np_Telcp=sum(molf.*elc_lad_Np(:,1));

        errornew=Eelc_Np_avg-Eelc_Np_Telcp;
        dedTv=(errornew-error)/(Telc*0.001);
        if errornew-error==0
            dedTv=-error;
        end
        if abs(error/dedTv)>2e4
            error=-dedTv;
        end
        Telc=Telc-error/dedTv;

        Qe=elc_lad_Np(:,2).*exp(-elc_lad_Np(:,1)./kb./Telc);
        molf=Qe./sum(Qe);
        Eelc_Np_Telc=sum(molf.*elc_lad_Np(:,1));
        if Telc>10000000
            a=11;
        end
    end
    T_elc_avg(4)=Telc;
    T_elc_avg(5)=Te;
end
