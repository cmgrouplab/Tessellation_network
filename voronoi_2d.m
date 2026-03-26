function [V1,e] = voronoi_2d(f)
    A = readmatrix(f);
    A = A(:,[1,2]);
    N=A(1,1);
    d0=A(2,1);
    lx=A(3,1);
    ly=A(4,2);
    original=A(5:end,:);
    expand=periodic_duplicate(original, lx);
    
    %plot config
    %x=A(5:5+N-1,1);
    %y=A(5:5+N-1,2);
    %for i=1:N
    %    for j=-1:1
    %        for k=-1:1
    %            circle(x(i)+j*l,y(i)+k*l,d0/2.0);
    %            hold on;
    %        end
    %    end
    %end
    % voronoi(expand(:,1), expand(:,2),'r');
    % axis([0.0 lx 0.0 ly]);
    % axis square;
    % set(gca,'xtick',[],'ytick',[]);
    %
    
    [V, C]=voronoin(expand);
    IsCentralPoint=zeros(length(V),1);
    N_ct = 0;
    for i=2:length(V)
        if (V(i,1)>0) && (V(i,1)<lx) && (V(i,2)>0) && (V(i,2)<ly)
           IsCentralPoint(i)=1;
           N_ct=N_ct+1;
           V1(N_ct,:)=V(i,:);
        end
    end
    
    temp_ct=0;
    for i=1:length(C)
        ind=C{i};
        central_ind=0;
        eff_ind=1;
        for j=1:length(ind)
            if IsCentralPoint(ind(1,j))==1
                central_ind=1;
            end
        end
        if central_ind==1
            if eff_ind==1
                temp_ct=temp_ct+1;
                for j=1:length(ind)
                   tx=V(ind(1,j),1);
                   ty=V(ind(1,j),2);
                   if IsCentralPoint(ind(1,j))~=1
                       if tx<0
                           tx=tx+lx;
                       elseif tx>lx
                           tx=tx-lx;
                       end
                       if ty<0
                           ty=ty+ly;
                       elseif ty>ly
                           ty=ty-ly;
                       end
                   end
                   min_dis2=100.0;
                   temp_index=0;
                   for t=1:length(V1)  
                     temp_dist=(tx-V1(t,1))*(tx-V1(t,1))+(ty-V1(t,2))*(ty-V1(t,2));
                     if min_dis2>temp_dist
                         min_dis2=temp_dist;
                         temp_index=t;
                     end
                   end
                   C1(temp_ct,j)=temp_index;
                end
            end
        end
    end
    
    
    H=zeros(length(V1),length(V1)); %connectivity matrix
    for i=1:length(C1)
        num_ct=0;
        for j=1:length(C1(i,:))
            if C1(i,j)>0
                num_ct=num_ct+1;
            end
        end
            
        for j=1:(num_ct-1)
            H(C1(i,j),C1(i,j+1))=1;
            H(C1(i,j+1),C1(i,j))=1;
        end
        H(C1(i,1),C1(i,num_ct))=1;
        H(C1(i,num_ct),C1(i,1))=1;
    end
    
    V2(1,1)=length(V1);
    V2(2,1)=d0;
    V2(3:4,1)=A(3:4,1);
    V2(3:4,2)=A(3:4,2);
    V2(5:5+length(V1)-1,:)=V1(1:length(V1),:);

    e=get_edges(H,V1,lx,ly);
    % writematrix('./voronoi_vertex.txt', V2, 'delimiter','\t','precision',15);
end
