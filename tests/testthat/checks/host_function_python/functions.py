import numpy as np

def log_likelihood(B, X, Y):
  B, X, Y = np.asarray(B), np.asarray(X), np.asarray(Y)
  assert B.shape == (2, 3)
  return float(np.sum(-0.5*np.log(2*np.pi) - np.log(0.8) - 0.5*((Y - X @ B)/0.8)**2))
