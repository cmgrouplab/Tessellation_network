function edges = get_edges(AdjMat,V,lx,ly)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
    a_tril=tril(AdjMat,-1);
    [rowa,cola]=find(a_tril);
    for i = 1:size(rowa)
        edges(i,1)=rowa(i);edges(i,2)=cola(i);
        
        if abs(V(rowa(i),1) - V(cola(i),1)) > 0.5*lx
            dx = lx - abs(V(rowa(i),1) - V(cola(i),1));
        else
            dx = abs(V(rowa(i),1) - V(cola(i),1));
        end
        if abs(V(rowa(i),2) - V(cola(i),2)) > 0.5*ly
            dy = ly - abs(V(rowa(i),2) - V(cola(i),2));
        else
            dy = abs(V(rowa(i),2) - V(cola(i),2));
        end

        edges(i,3)=sqrt(dx^2+dy^2);
    end
end