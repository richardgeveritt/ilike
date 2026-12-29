function log_likelihood(B, X, Y)
  size(B) == (2, 3) || error("B has the wrong shape")
  sum(-0.5*log(2*pi) .- log(0.8) .- 0.5*((Y - X*B)/0.8).^2)
end
