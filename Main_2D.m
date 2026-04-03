%% 2D case

clear all 
close all


%% Initialisation

MainTStart = tic;
fprintf('\n\n\n**Starting new simulation**')

choice = 1; % 0:damped pendulum - 1:inverted-time Van der Pol - 2:nlsys
[f,xb,ab] = sys_func(choice); % xb: bound of X - ab: bound of A

X = Polyhedron([-1 0; 1 0; 0 -1; 0 1], xb*[1; 1; 1; 1]); % Constraint set
A = Polyhedron([-1 0; 1 0; 0 -1; 0 1], ab*[1; 1; 1; 1]); % Target set
Tess_type = 0; % Tessellation type, 0:global - 1:local
tol = 2e-3; % Minimum tolerated distance between vertices

M = lipschitz2D(f,xb)+0.15; % Dimension-dependent Lipschitz constant

v = [[0;0],2*xb*(rand(2,2)-0.5)];
fv = f(v);
data.x = v; data.dx = f([data.x]);


%% Iterations

o = 0; % iterations counter

All_start = tic;
while true

    o = o+1;
    Nd(o) = length(data.x);
    fprintf('\n\nIteration %d:\nNumber of datapoints:%d.\n',o,Nd(o))

    [Pinter1,Pinter2,index,Poly_time(o)] = PolyhedronsConstruction(v,fv,M,X);
    [Ver,DT,exc,Tess_time(o)] = Vertices2(Pinter1,Pinter2,X,A,index,tol,xb,Tess_type);
    Nv(o) = length(Ver);
    Nc(o) = length(DT);

    crt = 0;
    for i = 2:length(Ver)
        cnd1 = Ver(i).incert_f1(1)*Ver(i).incert_f1(2)<=0;
        cnd2 = Ver(i).incert_f2(1)*Ver(i).incert_f2(2)<=0;
        cnd3 = length(Ver) < 400 && length(DT) < 800 && length(v) < 30;
        if (cnd1 || cnd2) && cnd3
            plot(Ver(i).x,Ver(i).y,'ko')
            v(:,end+1) = [Ver(i).x;Ver(i).y];
            data.x(:,end+1) = [Ver(i).x;Ver(i).y];
        elseif (cnd1 || cnd2) && ~cnd3
            crt = 1;
            tempVer = f([Ver(i).x;Ver(i).y]);
            data.x(:,end+1) = [Ver(i).x;Ver(i).y];
            Ver(i).incert_f1(:) = [tempVer(1),tempVer(1)];
            Ver(i).incert_f2(:) = [tempVer(2),tempVer(2)];
        end
        data.dx = f([data.x]);
    end

    if length(v)>length(fv)
        fprintf('\nAdded data points from incertitude with reloop option.\n')
        fv = f(v);
        fprintf('\nRelooping...\n')
        continue
    end

    if crt; fprintf('\nAdded data points from incertitude without reloop option.\n'); end

    [Ver,as,bs,toplot,Const_time(o),Opt_time(o)] = OptimisationProblem(Ver,A,DT,exc);
    All_time(o) = toc(All_start)

    [Ind_bad,V_bad] = bad_points([Ver.x],[Ver.y],[Ver.eps]);
    [pointlist,am,~] = sublevelset(Ver,DT,data.x,data.dx,0);

    if isempty(Ind_bad) || all([Ver(Ind_bad(:,1)).val]>am)
        [best_area,best_level] = level_sets(DT,Ver,as,bs,1);
        break
    else
        [~,temp_idmax] = max(Ind_bad(:,2));
        fprintf('\nAdded data points from slack with reloop option.\n')
        v(:,end+1) = V_bad(:,temp_idmax);
        data.x(:,end+1) = V_bad(:,temp_idmax);
        fv = f(v);
        data.dx = f(data.x);
        fprintf('\nRelooping...\n')
        continue
    end
    
end

fprintf('Result achieved.\n')
Final_all_time = toc(MainTStart)