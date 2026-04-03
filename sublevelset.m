function [pointlist,am,plt] = sublevelset(Ver,DT,data,fdata,fig)

    
    am = min([Ver([Ver.dX] == 1).val])-0.01;
    seglist = [];
    
    if fig
        figure
        hold on
        scatter(data(1,:), data(2,:))
        quiver(data(1,:), data(2,:), fdata(1,:), fdata(2,:))
    else
        hold on
    end
    grid on

    for d = 1:length(DT)
        e = [1 2; 2 3; 3 1];
        points = [];
        for i = 1:3
            v1 = Ver(DT(d,e(i,1))).val;
            v2 = Ver(DT(d,e(i,2))).val;
            if (v1-am)*(v2-am) < 0
                p1 = [Ver(DT(d,e(i,1))).x, Ver(DT(d,e(i,1))).y];
                p2 = [Ver(DT(d,e(i,2))).x, Ver(DT(d,e(i,2))).y];
                lambda = (am-v1)/(v2-v1);
                p = (1-lambda)*p1 + lambda*p2;
                points = [points;p];
            end
            if size(points,1)==2
                plt = plot(points(:,1),points(:,2),'LineWidth',1.5,'Color','Red');
                seglist = [seglist;[points(1,:),points(2,:)]];
                break
            end
        end
    end
    
    seglist = round(seglist,8);

    % ordered_seg = zeros(size(seglist));
    % k = 1;
    % len = size(seglist,1);
    % ordered_seg(k,:) = seglist(1,:);
    % while len > 0
    %     for i = 1:len
    %         if ordered_seg(k,3:4) == seglist(i,1:2)
    %             if not(ordered_seg(k,1:2) == seglist(i,3:4))
    %                 ordered_seg(k+1,:) = seglist(i,:);
    %                 k = k+1;
    %                 seglist(i,:) = [];
    %                 len = size(seglist,1);
    %                 break
    %             end
    %         elseif ordered_seg(k,3:4) == seglist(i,3:4)
    %             if not(ordered_seg(k,1:2) == seglist(i,1:2))
    %                 ordered_seg(k+1,1:2) = seglist(i,3:4);
    %                 ordered_seg(k+1,3:4) = seglist(i,1:2);
    %                 k = k+1;
    %                 seglist(i,:) = [];
    %                 len = size(seglist,1);
    %                 break
    %             end
    %         end
    %     end
    % end
    pointlist = seglist; %ordered_seg(:,1:2);


end