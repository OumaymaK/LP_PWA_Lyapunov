function [Pinter1,Pinter2,index,Poly_time] = PolyhedronsConstruction(v,fv,M,X)

Tstart = tic;
fprintf('\n\nBeginning Polyhedra construction:\n')
clear P1 P11 P2 P12 P3 P21 P4 P22


tic
fprintf('\n- constructing cones...\n')
A1 = [ 0  0  0  0  -1
       1  0  0  0  -1
      -1  0  0  0  -1
       0  1  0  0  -1
       0 -1  0  0  -1
       0  0 -1  0   0
       0  0 -1  0  M(1)
       0  0  0 -1   0
       0  0  0 -1  M(2)];
for i = 1:length(v(1,:))
    b1 = [0; v(1,i); -v(1,i); v(2,i); -v(2,i); -fv(1,i); -fv(1,i); -fv(2,i); -fv(2,i)];
    P1(i) = Polyhedron('A',A1,'b',b1);
    P11(i) = P1(i).projection(1:3);
    P21(i) = P1(i).projection([1 2 4]);
end

A2 = [ 0  0  0  0  -1
       1  0  0  0  -1
      -1  0  0  0  -1
       0  1  0  0  -1
       0 -1  0  0  -1
       0  0  1  0   0
       0  0  1  0  M(1)
       0  0  0  1   0
       0  0  0  1  M(2)];
for i = 1:length(v(1,:))
    b2 = [0; v(1,i); -v(1,i); v(2,i); -v(2,i); fv(1,i); fv(1,i); fv(2,i); fv(2,i)];
    P2(i) = Polyhedron('A',A2,'b',b2);
    P12(i) = P2(i).projection(1:3);
    P22(i) = P2(i).projection([1 2 4]);
end
toc


tic
fprintf('\n- intersection of cones:\n')
nb = size(P11(1).A,1);
ctr = 1:nb;

clear Paux Rx ext_Sens Pext Pinter1
for j = 1:length(v(1,:))
    for i = 1:nb
        Paux(i) = Polyhedron('A',[P11(j).A(ctr(ctr~=i),:)],'b',[P11(j).b(ctr(ctr~=i))],'Ae',[P11(j).A(i,:)],'be',[P11(j).b(i,:)]);
        Rx(i) = X.intersect(Paux(i).projection(1:2));
        ext_Sens(i) = Polyhedron('A',[-P11(j).A(i,:);-P12(j).A(i,:);[Rx(i).A zeros(size(Rx(i).A,1),1)]],'b',[-P11(j).b(i);-P12(j).b(i);Rx(i).b]);
    end
    Pext{j} = PolyUnion(ext_Sens);
end

figure(1),clf
Pinter1 = Pext{1};
for j = 2:length(Pext)
    Pinter1 = intersect_poly_unions(Pinter1,Pext{j},X);
end
fprintf('\n     *Pinter1 done\n')
toc
subplot(1,2,1)
Pinter1.plot('alpha',.1)

nb = size(P21(1).A,1);
ctr = 1:nb;

clear Paux Rx ext_Sens Pext Pinter2
for j = 1:length(v(1,:))
    for i = 1:nb
        Paux(i) = Polyhedron('A',[P21(j).A(ctr(ctr~=i),:)],'b',[P21(j).b(ctr(ctr~=i))],'Ae',[P21(j).A(i,:)],'be',[P21(j).b(i,:)]);
        Rx(i) = X.intersect(Paux(i).projection(1:2));
        ext_Sens(i) = Polyhedron('A',[-P21(j).A(i,:);-P22(j).A(i,:);[Rx(i).A zeros(size(Rx(i).A,1),1)]],'b',[-P21(j).b(i);-P22(j).b(i);Rx(i).b]);
    end
    Pext{j} = PolyUnion(ext_Sens);
end

Pinter2 = Pext{1};
for j = 2:length(Pext)
    Pinter2 = intersect_poly_unions(Pinter2,Pext{j},X);
end
fprintf('\n     *Pinter2 done\n')
toc
subplot(1,2,2)
Pinter2.plot('alpha',.1)

tic
fprintf('\n- plotting projections...\n')
figure(2),clf
subplot(1,2,1)
for j = 1:Pinter1.Num
    plot(Pinter1.Set(j).projection(1:2),'alpha',.1)
    hold on
end
subplot(1,2,2)
for j = 1:Pinter2.Num
    plot(Pinter2.Set(j).projection(1:2),'alpha',.1)
    hold on
end
toc

tic
fprintf('\n- matching Polyhedra over dimensions...\n')
[index,Pinter1,Pinter2] = match_projections(Pinter1,Pinter2);
toc

fprintf('\nPolyhedra construction done.\nNumber of Polyhedra: %d.\n',length(index))
Poly_time = toc(Tstart)
clear Tstart

end