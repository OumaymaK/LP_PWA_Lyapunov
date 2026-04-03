function [index,Pinter1,Pinter2] = match_projections(Pinter1,Pinter2)

num1 = Pinter1.Num;
num2 = Pinter2.Num;

if num1 ~= num2
    warning('Number of polyhedra is unequal across dimensions!\n %d ~= %d\n',num1,num2)
    pause 
end

for i = 1:num1
    P1(i) = Pinter1.Set(i).projection([1 2]);
    P1(i).minHRep();
end

for j = 1:num2
    P2(j) = Pinter2.Set(j).projection([1 2]);
    P2(j).minHRep();
end

tol = 5e-5;
index = zeros(num1,1);

for i = 1:num1
    for j = 1:num2
        if P1(i).contains(P2(j), tol) && P2(j).contains(P1(i), tol)
            index(i) = j;
            break;
        end
    end
end

keep = index > 0;
Pinter1 = PolyUnion('Set',Pinter1.Set(keep));
Pinter2 = PolyUnion('Set',Pinter2.Set(index(keep)));
num1 = Pinter1.Num;
num2 = Pinter2.Num;

for i = 1:num1
    P1(i) = Pinter1.Set(i).projection([1 2]);
    P1(i).minHRep();
end

for j = 1:num2
    P2(j) = Pinter2.Set(j).projection([1 2]);
    P2(j).minHRep();
end

index = zeros(num1,1);

for i = 1:num1
    for j = 1:num2
        if P1(i).contains(P2(j), tol) && P2(j).contains(P1(i), tol)
            index(i) = j;
            break;
        end
    end
end


end



    % 
    % C1 = zeros(Pinter1.Num,4);
    % for i = 1:Pinter1.Num
    %     data1 = Pinter1.Set(i).chebyCenter;
    %     C1(i,:) = [i,data1.x(1:2)',data1.r];
    % end
    % [~,I1] = sort(C1(:,4));
    % C1 = C1(I1)
    % 
    % C2 = zeros(Pinter2.Num,4);
    % for i = 1:Pinter2.Num
    %     data2 = Pinter2.Set(i).chebyCenter;
    %     C2(i,:) = [i,data2.x(1:2)',data2.r];
    % end
    % [~,I2] = sort(C2(:,4));
    % C2 = C2(I2)
    % 
    % for i = 1:min(Pinter1.Num,Pinter2.Num)
    %     if (C1(i,4) < 1e-4) || (C2(i,4) < 1e-4)
    %         break
    %     end
    % end
    % 
    % C1 = C1(1:i-1,:);
    % [~,I1] = sort(C1(:,1));
    % C1 = C1(I1);
    % C2 = C2(1:i-1,:);
    % [~,I2] = sort(C2(:,1));
    % C2 = C2(I2);
    % 
    % for j = 1:i-1
    %     Ptemp1(j) = Pinter1.Set(C1(j,1));
    %     Ptemp2(j) = Pinter2.Set(C2(j,1));
    % end
    % Pinter1 = PolyUnion(Ptemp1);
    % Pinter2 = PolyUnion(Ptemp2);




% C1 = zeros(Pinter1.Num,3);
% C2 = zeros(Pinter1.Num,3);
% for i = 1:Pinter1.Num
%     data1 = Pinter1.Set(i).chebyCenter;
%     data2 = Pinter2.Set(i).chebyCenter;
%     if (data1.r > 1e-4) && (data2.r > 1e-4)
%         C1(i,:) = [data1.x(1:2)',data1.r,Pinter1.Set(i).volume];
%         C2(i,:) = [data2.x(1:2)',data2.r,Pinter1.Set(i).volume];
%     end
% end
% % check chebybowl to eliminate degenerate sets
% 
% index = zeros(2,length(C1));
% for i = 1:length(C1)
%     [m,ind] = min(vecnorm(C2-C1(i,:),2,2));
%     if m<1e-3
%         index(2,i) = ind;
%     else
%         warning('Chebychev centers are far from each other')
%         i
%         ind
%         index(2,i) = i;
%         % check if chebycenter x y of C2 is in projection of C1
%         figure(4),clf
%         subplot(1,3,1)
%         plot(Pinter1.Set(i).projection(1:2),'alpha',.1)
%         subplot(1,3,2)
%         plot(Pinter2.Set(ind).projection(1:2),'alpha',.1)
%         subplot(1,3,3)
%         plot(Pinter2.Set(i).projection(1:2),'alpha',.1)
%         pause
%     end
% end
% 
% 
% for i = 1:length(C1)
%     [~,index(1,i)] = find(index(2,:)==i);
% end