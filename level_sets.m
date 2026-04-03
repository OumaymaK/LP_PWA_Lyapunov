function [best_area,best_level] = level_sets(DT,Ver,as,bs,fig)

temp_sample = [];
temp_val_sample = [];
for i = 1:length(DT)
    temp_vtx = [[Ver(DT(i,:)).x];[Ver(DT(i,:)).y]];
    temp = drchrnd([1,1,1],100);
    temp = temp*temp_vtx';
    temp_sample = [temp_sample;temp];
    temp = double(as(i,:)*temp'+bs(i));
    temp_val_sample = [temp_val_sample;temp'];
end

F = scatteredInterpolant(temp_sample(:,1), temp_sample(:,2), temp_val_sample);
xq = linspace(min(temp_sample(:,1)),max(temp_sample(:,1)),30);
yq = linspace(min(temp_sample(:,2)),max(temp_sample(:,2)),30);
[Xq, Yq] = meshgrid(xq,yq);
if fig
    figure
end
hold on
zq = F(Xq,Yq);
contour(Xq, Yq, zq, 25);
colorbar
grid on

levels = linspace(min(zq(:)), max(zq(:)), 30);

best_area = 0;
best_level = NaN;
for L = levels
    xq = linspace(min(temp_sample(:,1)),max(temp_sample(:,1)),30);
    yq = linspace(min(temp_sample(:,2)),max(temp_sample(:,2)),30);
    [Xq, Yq] = meshgrid(xq,yq);
    zq = F(Xq,Yq);
    Mat = contourc(xq, yq, zq, [L L]);
    k = 1;
    while k < size(Mat,2)
        npts = Mat(2,k);
        xq = Mat(1,k+1:k+npts);
        yq = Mat(2,k+1:k+npts);
        if norm([xq(1)-xq(end), yq(1)-yq(end)]) < 1e-6
            A = polyarea(xq,yq);
            if A > best_area
                best_area = A;
                best_level = L;
            end
        end
        k = k+npts+1;
    end
end

contour(Xq, Yq, zq, [best_level best_level],'Color','r','LineWidth',1.1);


end


