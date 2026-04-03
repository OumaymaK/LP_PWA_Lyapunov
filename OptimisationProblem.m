function [Ver,as,bs,toplot,Const_time,Opt_time] = OptimisationProblem(Ver,A,DT,exc)

Tstart = tic;
fprintf('\n\nBeginning optimisation problem:\n')

tic
fprintf('\n- defining constraints...\n')
n_V_pwa = length(Ver);

clear toplot tempX tempF tempF1 tempF2 tempF3 tempF4 tempC a b eps con
toplot = [];
a = sdpvar(size(DT,1),2);
b = sdpvar(size(DT,1),1);
eps = sdpvar(n_V_pwa,1);
con = eps(:) >= -2;
for i = 1:n_V_pwa
    tempX = [Ver(i).x; Ver(i).y];
    tempF1 = [Ver(i).incert_f1(1); Ver(i).incert_f2(1)];
    tempF2 = [Ver(i).incert_f1(2); Ver(i).incert_f2(1)];
    tempF3 = [Ver(i).incert_f1(2); Ver(i).incert_f2(2)];
    tempF4 = [Ver(i).incert_f1(1); Ver(i).incert_f2(2)];
    tempC = Ver(i).Delaunay;
    for j = 1:size(tempC,1)
        con = [con, a(tempC(j),:)*tempX + b(tempC(j)) >= 0];
        cnd1 = ~(any(find(exc == tempC(j)))); % Ver(i).incert_f1(1)*Ver(i).incert_f1(2)>0;
        cnd2 = ~(A.contains([Ver(i).x;Ver(i).y])); % Ver(i).incert_f2(1)*Ver(i).incert_f2(2)>0;
        if cnd1 && cnd2
            toplot = [toplot, tempC(j)];
            con = [con, a(tempC(j),:)*tempF1 <= eps(i)];
            con = [con, a(tempC(j),:)*tempF2 <= eps(i)];
            con = [con, a(tempC(j),:)*tempF3 <= eps(i)];
            con = [con, a(tempC(j),:)*tempF4 <= eps(i)];
        end
        if j <= size(tempC,1)-1
            con = [con, a(tempC(j),:)*tempX + b(tempC(j)) == a(tempC(j+1),:)*tempX + b(tempC(j+1))];
        end
    end
end
Const_time = toc

tic
fprintf('\n- beginning optimisation...\n')
optimize(con,sum(eps),sdpsettings('solver','mosek'))
Opt_time = toc


as = value(a); bs = value(b); eps = value(eps);
for i = 1:n_V_pwa
    Ver(i).val = as(Ver(i).Delaunay(1),:)*[Ver(i).x;Ver(i).y] + bs(Ver(i).Delaunay(1));
    Ver(i).eps = eps(i);
end

figure,clf
trisurf(DT(toplot,:),[Ver.x],[Ver.y],[Ver.val],'FaceAlpha',0.6)
xlabel('\theta')
ylabel('\omega')
zlabel('V(x)')
grid on
colorbar

fprintf('\nOptimisation problem done.\n')
toc(Tstart)
clear Tstart

end