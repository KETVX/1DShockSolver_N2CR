% function Keq=Keq_DB(T,react,product)
%     NA=6.02214076e23;
%     % react/product = [partition, energy, stoichiometric]
%     
%     kb= 1.380649e-23; % J/K
%     par_react=1; par_product=1;
%     reactE=0;    productE=0;
% 
%     % multiplication of reactants' partitions
%     for i=1:size(react,1)
%         par_react= power(react(i,1),react(i,3))*par_react;
%         reactE=react(i,2)*react(i,3)+reactE;
%     end
% 
%     % multiplication of products' partitions
%     for i=1:size(product,1)
%         par_product= power(product(i,1),product(i,3))*par_product;
%         productE=product(i,2)*product(i,3)+productE;
%     end
%     deltaE=productE-reactE;
%     Keq=par_product/par_react*exp(-deltaE/kb/T);
%     
% %     if exp(-deltaE/kb/T)==0 || Keq<1e-200
% %         Keq=1;
% %         aa=1;
% % % %         fprintf('\n !!!!!!!!!!!!!Keq error!!!!!!!!\n');sometime
% % % %         exp(-deltaE/kb/T) or  Keq is too small such that makes Keq become 0
% %     end
% 
% end

function Keq = Keq_DB(T, react, product)
    % react / product: [partition, energy, stoichiometric]
    % 例如 react(i,:) = [q_i, E_i, ν_i]

    kb = 1.380649e-23;  % J/K

    % ---- 向量化计算 ----
    % log(q^ν) = ν*log(q)
    par_react_log   = sum(react(:,3)   .* log(react(:,1)));
    par_product_log = sum(product(:,3) .* log(product(:,1)));

    % 总能量
    reactE   = sum(react(:,2)   .* react(:,3));
    productE = sum(product(:,2) .* product(:,3));

    % ΔE
    deltaE = productE - reactE;

    % 用 log 表达避免下溢
    lnKeq = (par_product_log - par_react_log) - deltaE / (kb*T);
    Keq   = exp(lnKeq);

    % 可选防溢/防下溢保护
%     if Keq < 1e-200
%         Keq = 1e-200;
%     elseif Keq > 1e200
%         Keq = 1e200;
%     end
end
