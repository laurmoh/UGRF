function out=check_anlge_wrap(ang,option)
%if option=0 +/- pi
%if option=1 +/- pi/2

out=ang;
if(option==0)
    if(ang>pi)
        out=ang-2*pi;
    end
    if(ang<-pi)
        out=ang+2*pi;
    end
end

if(option==1)
    if(ang>(pi/2))
        out=ang-pi;
    end
    if(ang<(-pi/2))
        out=ang+pi;
    end
end