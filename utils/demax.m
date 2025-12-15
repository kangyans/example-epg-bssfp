function x = demax(x)
    x = x./max(abs(x(:)));
end