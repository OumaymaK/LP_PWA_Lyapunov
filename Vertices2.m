function [Ver,DT,exc,Tess_time] = Vertices2(Pinter1,Pinter2,X,A,id,e,xb,tri)

Tstart = tic;
fprintf('\n\nBeginning tessellation construction:\n')

tic
fprintf('\n- defining vertices...\n')
Pss = [0,0];
k = 1;
Ver(k).x = Pss(k,1);
Ver(k).y = Pss(k,2);
Ver(k).incert_f1 = [0,0];
Ver(k).incert_f2 = [0,0];


for i = 1:Pinter1.Num

    Stemp(i) = Pinter1.Set(i).projection(1:2);
    Stemp(i).minHRep();
    Stemp(i).normalize();
    Stemp(i).computeVRep();
    Vaux1 = Pinter1.Set(i).V(:,1:2);
    Vaux2 = Pinter2.Set(i).V(:,1:2); % Stemp(i).V;
    Aaux1 = Pinter1.Set(i).A;
    baux1 = Pinter1.Set(i).b;
    Aaux2 = Pinter2.Set(id(i)).A;
    baux2 = Pinter2.Set(id(i)).b;

    for j = 1:size(Vaux1,1)
        x = Vaux1(j,:);
        if min(vecnorm(Pss-x,2,2)) >= e
            Pss(end+1,:) = x;
            k = k+1;
            Ver(k).x = Pss(k,1);
            Ver(k).y = Pss(k,2);
            [lb,ub] = uncertainty(Aaux1,baux1,X,x);
            Ver(k).incert_f1 = [lb,ub];
            [lb,ub] = uncertainty(Aaux2,baux2,X,x);
            Ver(k).incert_f2 = [lb,ub];
        end
    end

    for j = 1:size(Vaux2,1)
        x = Vaux2(j,:);
        if min(vecnorm(Pss-x,2,2)) >= e
            Pss(end+1,:) = x;
            k = k+1;
            Ver(k).x = Pss(k,1);
            Ver(k).y = Pss(k,2);
            [lb,ub] = uncertainty(Aaux1,baux1,X,x);
            Ver(k).incert_f1 = [lb,ub];
            [lb,ub] = uncertainty(Aaux2,baux2,X,x);
            Ver(k).incert_f2 = [lb,ub];
        end
    end

end

% Atemp = A.V;
% for i = 1:4
%     k = k+1;
%     Ver(k).x = Atemp(i,1);
%     Ver(k).y = Atemp(i,2);
% end

toc

figure(3),clf
hold on
for j = 1:Pinter1.Num
    plot(Pinter1.Set(j).projection(1:2),'alpha',.05)
    hold on
end
plot([Ver.x],[Ver.y],'*')


tic
fprintf('\n- constructing Delaunay triangulation...\n')
if tri == 0
    DT = delaunay([Ver.x],[Ver.y]);
elseif tri == 1
    DT = [];
    for i = 1:Pinter1.Num
        templist = [];
        for j = 1:k
            if Stemp(i).distance([Ver(j).x;Ver(j).y]).dist < e
                templist(:,end+1) = [j;Ver(j).x;Ver(j).y];
                % if j>=k-3
                %     Aaux1 = Pinter1.Set(i).A;
                %     baux1 = Pinter1.Set(i).b;
                %     Aaux2 = Pinter2.Set(id(i)).A;
                %     baux2 = Pinter2.Set(id(i)).b;
                %     [lb,ub] = uncertainty(Aaux1,baux1,X,x);
                %     Ver(j).incert_f1 = [lb,ub];
                %     [lb,ub] = uncertainty(Aaux2,baux2,X,x);
                %     Ver(j).incert_f2 = [lb,ub];
                % end
            end
        end
        if size(templist,2)>=3
            DTsub = delaunay(templist(2,:)',templist(3,:)');
            DTsub = [templist(1,DTsub(:,1))',templist(1,DTsub(:,2))',templist(1,DTsub(:,3))'];
            DT = [DT; DTsub];
        end
    end
end
toc

figure,clf
hold on
% for i = 1:Pinter1.Num
%     plot(Stemp(i),'alpha',.05,'FaceAlpha',0.05)
%     hold on
% end
plot([Ver.x],[Ver.y],'*')
[exc,~] = find(DT==1);
triplot(DT,[Ver.x],[Ver.y]);
triplot(DT(exc,:),[Ver.x],[Ver.y],'r');
grid on

[Ver.dX] = deal(0);
[Ver([Ver.x] >= xb-1e-8).dX] = deal(1);
[Ver([Ver.y] >= xb-1e-8).dX] = deal(1);
[Ver([Ver.x] <= -xb+1e-8).dX] = deal(1);
[Ver([Ver.y] <= -xb+1e-8).dX] = deal(1);

for i = 1:k
    [Ver(i).Delaunay,~] = find(DT == i);
    if isempty(Ver(i).incert_f1) || isempty(Ver(i).incert_f2)
        warning('One (or both) uncertainty set(s) for vertex %d is (are) empty', i)
        pause
    elseif anynan(Ver(i).incert_f1) || anynan(Ver(i).incert_f2)
        warning('One (or both) uncertainty set(s) for vertex %d contain(s) NaN', i)
        pause
    end
end

fprintf('\nTessellation construction done.\nNumber of vertices:%d.\nNumber of cells:%d.\n',length(Ver),length(DT))
Tess_time = toc(Tstart)
clear Tstart

end


    % figure(4),clf
    % plot(Stemp(i),'alpha',.1)
    % hold on
        % plot(templist(2,:)',templist(3,:)','*')
        % triplot(DTsub,[Ver.x],[Ver.y]);
        % pause(1)