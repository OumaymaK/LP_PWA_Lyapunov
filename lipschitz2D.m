function M = lipschitz2D(f,xb)

    syms x1 x2
    Ja = jacobian(f([x1;x2]),[x1;x2]);
    nb = 21;
    [z1,z2] = meshgrid(linspace(-xb,xb,nb),linspace(-xb,xb,nb));
    Y1 = zeros(size(z1));
    Y2 = zeros(size(z1));
    Y = zeros(size(z1));
    for i = 1:size(Y1,1)
        for j = 1:size(Y1,2)
            x1 = z1(i,j); x2 = z2(i,j);
            Y(i,j) = norm(subs(Ja),inf);
            Y1(i,j) = norm(subs(Ja(1,:)),inf);
            Y2(i,j) = norm(subs(Ja(2,:)),inf);
        end
    end
    max(max(Y))
    M = [max(max(Y1));max(max(Y2))];
    
end

