function Puout = intersect_poly_unions(Pin1,Pin2,X)

    Pout = Polyhedron.empty;
    for i = 1:Pin1.Num
        for j = 1:Pin2.Num
            Pint = Pin1.Set(i).intersect(Pin2.Set(j));
            if ~Pint.isEmptySet
                Pint.minHRep();
                Pint.normalize();
                if Pint.chebyCenter.r > 8e-5 && X.contains(Pint.projection(1:2))
                    Pout(end+1) = Pint;
                end
            end
        end
    end
    Puout = PolyUnion(Pout);
    Puout.reduce();

end

