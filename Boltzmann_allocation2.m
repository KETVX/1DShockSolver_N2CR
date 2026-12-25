function molf=Boltzmann_allocation2(Ttr,Tv_N2X,Tv_exc,Telc,N2_vib_lad,elc_lad,type)
    kb= 1.380649e-23; % J⋅Hz^−1
    NA=6.02214076e23;
    cmntoJ=1.986e-23; % 1 cm-1
    h = 6.62607e-34;  % J/HZ
    c = 2.99792458e10; % cm/s
    elc_lad(:,1)   =elc_lad(:,1)*(1/NA);
    N2_vib_lad(:,1)=N2_vib_lad(:,1)*(1/NA);

    switch type
        case {'N2_electronic','N2p_electronic'}
            DegSpNc=2;  Qe=zeros(size(elc_lad,1),1);
            for i=1:size(elc_lad,1)

                v_max= elc_lad(i,7);
                Be= elc_lad(i,16);
                alpha_e= -elc_lad(i,17);
                v=(0:v_max-1)';
                % rotational partition function of each vibrational level
                Bv=repmat(Be,v_max,1)-alpha_e*(v+1/2);
                SumQR=(Ttr./(1.4388.*Bv))./DegSpNc; % 1.4388=h*c/kb (cm)
                SumQR=(Ttr./(1.4388.*Be))./DegSpNc;
%                 SumQR=1;

                % vibrational partition function of each electronic level
                if strcmp(type,'N2_electronic')==1 && i==1
                    Gv=N2_vib_lad(:,1);
                    SumQv=sum(exp(-Gv/kb/Tv_N2X))*SumQR;
                else
%                     Gv=cal_Ev(elc_lad(i,9:12),v_max);
%                     Gv=Gv-Gv(1);
%                     Qv=exp(-Gv/kb/Tv_exc).*SumQR;
                    thetav=elc_lad(i,9)*c*h/kb;
                    SumQv=1/(1-exp(-thetav/Tv_exc))*SumQR;
                end
                
                % Harmonic oscillator
%                 if strcmp(type,'N2_electronic')==1 && i==1
%                     Qv=sum(exp(-(N2_vib_lad(:,1))./kb/Tv_N2X))*SumQR;
%                 else
%                     thetav=elc_lad(i,9)*c*h/kb;
%                     Qv=1./(1-exp(-thetav./Te))*SumQR;
%                 end

                % electronic partition function
                Qe(i)=elc_lad(i,2).*exp(-elc_lad(i,1)/kb/Telc).*SumQv;
            end

            molf=Qe./sum(Qe);

        case {'A_electronic'}
            Qe=elc_lad(:,2).*exp(-elc_lad(:,1)./kb./Telc);
            molf=Qe./sum(Qe);

        case {'N2_vibrational'}
            DegSpNc=2;
            v_max= elc_lad(1,7);
            Gv=N2_vib_lad(:,1);
            Be= elc_lad(1,16);
            alpha_e= -elc_lad(1,17);
            v=(0:v_max-1)';

            % rotational partition function of each vibrational level
            Bv=repmat(Be,v_max,1)-alpha_e*(v+1/2);
            SumQR=(Ttr./(1.4388.*Bv))./DegSpNc; % 1.4388=h*c/kb (cm)

            % vibrational partition function
            Qv=exp(-Gv/kb/Tv_N2X).*SumQR;
            molf=Qv./sum(Qv);

%             Qv=N2_vib_lad(:,2).*exp(-N2_vib_lad(:,1)./kb./Tv_N2X);
%             molf=Qv./sum(Qv);
        case {'M_EXC_vib'}
            DegSpNc=2; 
            v_max= elc_lad(7);
            Gv=cal_Ev(elc_lad(9:12),v_max);
            Gv=Gv-Gv(1);
            Be= elc_lad(16);
            alpha_e= -elc_lad(17);
            v=(0:v_max-1)';

            % rotational partition function of each vibrational level
            Bv=repmat(Be,v_max,1)-alpha_e*(v+1/2);
            SumQR=(Ttr./(1.4388.*Bv))./DegSpNc; % 1.4388=h*c/kb (cm)
            SumQR=(Ttr./(1.4388.*Be))./DegSpNc;
%             SumQR=1;
            % vibrational partition function of each electronic level
%             Qv=exp(-Gv/kb/Tv_exc).*SumQR;
%             molf=Qv./sum(Qv);
            epsv = elc_lad(9)*c*h;
            v=(0:v_max-1)';
            Gv=v.*epsv;
            Qv=exp(-Gv./(kb*Tv_exc)).*SumQR;
            molf=Qv./sum(Qv);
    end
end
