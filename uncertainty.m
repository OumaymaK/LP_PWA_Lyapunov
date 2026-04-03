function [lb,ub] = uncertainty(Aaux,baux,Xb,x)

z = sdpvar(1,3);
assign(z(1:2),x)
con = [Aaux(:,3)*z(3)' <= baux-Aaux(:,1:2)*x(1:2)', Xb.A*z(1:2)' <= Xb.b, z(1:2) == x(1:2)];
optimize(con, z(3), sdpsettings('solver','mosek','verbose',0));
lb = value(z(3));

z = sdpvar(1,3);
assign(z(1:2),x)
con = [Aaux(:,3)*z(3)' <= baux-Aaux(:,1:2)*x(1:2)', Xb.A*z(1:2)' <= Xb.b, z(1:2) == x(1:2)];
optimize(con, -z(3), sdpsettings('solver','mosek','verbose',0));
ub = value(z(3));

end