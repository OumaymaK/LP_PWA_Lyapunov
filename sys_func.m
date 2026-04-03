function [f,xb,ab] = sys_func(choice)

if choice == 0          % damped pendulum
    f = @(x) [x(2,:); -sin(x(1,:)) - 2*x(2,:)];
    xb = 1; ab = .1;

elseif choice == 1      % Van der Pol
    f = @(x) [-2*x(2,:); -10*(0.21-x(1,:).^2).*x(2,:) + 0.8*x(1,:)];
    xb = .5; ab = .05;
    
elseif choice == 2      % nonlinear system
    f = @(x) [-.9*sin(x(1,:)).*cos(x(2,:))+.2*x(1,:).*x(2,:)+.25*x(2,:).^2;
        -sin(x(2,:)).*abs(x(1,:)+.2)+.5*x(1,:).*(x(2,:))./(cos(x(2,:)-.3*x(1,:)))];%-.0*x(2,:)];
    xb = .4; ab = .04;
end

end