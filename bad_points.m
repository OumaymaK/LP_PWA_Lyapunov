function [bad_ind,bad_points] = bad_points(x,y,eps)

    clear bad_ind bad_points
    bad_ind = [];
    bad_points = [];
    for c = 1: length(x)
        if eps(c) >= 0
            bad_ind = [bad_ind; [c, eps(c)]];
        end
    end

    figure
    hold on
    if not(size(bad_ind)==0)
        bad_points = zeros(2, length(bad_ind(:,1)));
        for ml = 1:length(bad_ind(:,1))
            bad_points(:,ml) = [x(bad_ind(ml,1)); y(bad_ind(ml,1))]; % points' coordinates
        end
        scatter(bad_points(1,:), bad_points(2,:), 50, 'yellow', 'filled')
        hold on
        %scatter(bad_points(1,:), bad_points(2,:), bad_ind(:,2).*200./max(bad_ind(:,2)), 'r', 'filled')
    end
    scatter(x, y, 3, 'b')
    grid on

end

