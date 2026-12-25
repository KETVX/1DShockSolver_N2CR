%% SPMD  
%example 1  
% spmd   
% A = rand(3,2); %generate a matrix A for each lab(worker)  
% end  
% for i = 1:length(A)  
%     figure; imagesc(A{i});   
% end  
%   
% %example 2  
% a = 3;  
% b = 4;  
% spmd  
%     c = labindex();  
%     d = c+a;  
% end  
% c{2} = 5;  
% spmd  
%     f = c*b;  
% end  
% for i = 1:length(f)  
%     fprintf('%d\t',f{i});%access the value of each lab  
% end 
clear 
a=100;
b=100;
c=100;
spmd (3)
    if labindex==1 
        a = a+100
    elseif labindex==2 
        b=b
    else
        c=c-100
    end
end
a=a{1};
b=b{2};
c=c{3};

spmd (3)
    if labindex==1 
        b = b-10
    else
        c=c-10
    end
end

b=b{1};