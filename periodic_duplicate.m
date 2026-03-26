function expand = periodic_duplicate(original, l)
expand = original;
    for i = -1:1
        for j = -1:1
            if (i~=0)||(j~=0)
                temp(:,1)=original(:,1)+i*l;
                temp(:,2)=original(:,2)+j*l;
                expand=vertcat(expand, temp);
            end
        end
    end

end

