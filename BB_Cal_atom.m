function [Sor_BB, Radi_BB, QR] = BB_Cal_atom(data_BB,Ttr,Te,elc_lad,num,numSp,massSp,species)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K 
    h=6.62607015e-34; % J⋅Hz^−1
    c=299792458; % m/s
    cmntoJ=1.986e-23; % 1 cm-1
    NA=6.02214076e23;
    QR=0;
    Sor_BB=zeros(size(elc_lad,1),1);
    opticallyThickVUV = true;
    vuvCutoffWavelength = 200e-9;
    % wavelength, emission coefficient, absorption coefficient, upper deg,
    % upper number density, lower deg, lower number density; Einstein coefficent
    Radi_BB=zeros(size(data_BB,1),10);
    m=0;
    for k=1:length(data_BB)
        j=data_BB(k,1); % upper
        i=data_BB(k,2); % lower

        % calculate radiance emitted from the transitions
        Eij=elc_lad(j,1)-elc_lad(i,1); 
        lambij=1/Eij*cmntoJ*1e-2;                % wavelength, J to m
        niu=c/lambij;                            % frequency niu=c/lambda Hz
        if opticallyThickVUV && lambij < vuvCutoffWavelength
            betaEscape = 0.0;
        else
            betaEscape = 1.0;
        end
        if num(j)==0
            continue;
        end

        m=m+1;
        change   =data_BB(k,3)*betaEscape*num(j);
        Sor_BB(j)=Sor_BB(j)-change;
        Sor_BB(i)=Sor_BB(i)+change;

        Radi_BB(m,1)=1/lambij/1e2 ;              % wavenumber cm-1
        Radi_BB(m,2)=data_BB(k,3)*betaEscape*num(j)*Eij/4/pi; % emission W/(m3*sr)

        Radi_BB(m,4)=elc_lad(j,1);               % upper level energy
        Radi_BB(m,5)=elc_lad(j,2);               % upper level degeneracy
        Radi_BB(m,6)=num(j);                     % upper level number density 

        Radi_BB(m,7)=elc_lad(i,1);               % lower level energy
        Radi_BB(m,8)=elc_lad(i,2);               % lower level degeneracy 
        Radi_BB(m,9)=num(i);                     % lower level number density 

        Radi_BB(m,10)=data_BB(k,3);               % Einstein coefficent

        Radi_BB(m,3)=PK_Law(niu,Radi_BB(m,:),2); % absorption

        QR=QR+change*Eij;   

    end
%     Radi_BB=Radi_BB(1:m,:);
%     v=(2e4:0.5:10e4)'; %wavenumber cm-1
%     [v, ems_coe, abo_coe]=Voigt(v,Radi_BB,numSp,massSp,Ttr,Te,species) ;% emission coefficient W/(m3*cm-1*sr)
%     niu=c./(1./v*1e-2);
%     ems_Hz=ems_coe./(c*1e2);                 % emission coefficient W/(m3*Hz*sr)
%     abo_coe=PK_Law(niu,Radi_BB,ems_Hz,2);        % absorption coefficient m-1
%     Radi_BB=[v ems_coe abo_coe];
    Radi_BB=0;
%     for i=size(Radi_BB,1):-1:1
%         if Radi_BB(i,2)+Radi_BB(i,3)<1e-4
%             Radi_BB(i,:)=[];
%         end
%     end
end


