function Q=cal_partition(Ttr,Tv_N2X,Te,N2_vib_lad,elc_lad,type)
    % N2_vib_lad,elc_lad are in J/particle
    kb= 1.380649e-23; % J⋅Hz^−1
    h = 6.62607e-34;  % J/HZ
    NA=6.02214076e23;
    masswSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg
    Qtrans=power(2*pi*masswSp.*kb*Ttr/h/h,1.5); 

    switch type
        case {'N2_electronic','N2p_electronic'}
            DegSpNc=2;  Qe=zeros(size(elc_lad,1),1);
            for i=1:size(elc_lad,1)
                v_max= elc_lad(i,7);
                if strcmp(type,'N2electronic')==1 && i==1
                    Gv=N2_vib_lad(:,1);
                else
                    Gv=cal_Ev(elc_lad(i,9:12),v_max);
                    Gv=Gv-Gv(1);
                end
                Be= elc_lad(i,16);
                alpha_e= -elc_lad(i,17);
                v=(0:v_max-1)';

                % rotational partition function of each vibrational level
                Bv=repmat(Be,v_max,1)-alpha_e*(v+1/2);
                SumQR=(Ttr./(1.4388.*Bv))./DegSpNc; % 1.4388=h*c/kb (cm)
%                 SumQR=1;
                % vibrational partition function of each electronic level
                Qv=exp(-Gv/kb/Te).*SumQR;
                SumQv=sum(Qv);

                % electronic partition function
                Qe(i)=elc_lad(i,2).*exp(-elc_lad(i,1)/kb/Te).*SumQv;
            end

            Qint=Qe;

%             Qe=elc_lad(:,2).*exp(-elc_lad(:,1)./kb./Te);
%             molf=Qe./sum(Qe);
        case {'N_electronic','Np_electronic'}
            Qe=elc_lad(:,2).*exp(-elc_lad(:,1)./kb./Te);
            Qint=Qe;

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
            Qint=Qv;
%             Qe=N2_vib_lad(:,2).*exp(-N2_vib_lad(:,1)./kb./Tv_N2X);
%             molf=Qe./sum(Qe);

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
            % vibrational partition function of each electronic level
            Qv=exp(-Gv/kb/Te).*SumQR;
            Q=Qv;
    end

    switch type        
        case {'N2_electronic','N2_vibrational'}
            Q=Qint.*Qtrans(1);
        case {'N_electronic'}
            Q=Qint.*Qtrans(2);
        case {'N2p_electronic'}
            Q=Qint.*Qtrans(3);
        case {'Np_electronic'}
            Q=Qint.*Qtrans(4);
        case {'electron'}
            Q=2*power(2*pi*masswSp(5)*kb*Te/h/h,1.5);
    end
end
