require(nimble)

cat_p <- nimbleFunction(
  
  run = function (
    
    # detection parameters
    # stochastic from priors, all scalar
    # baseline hazard of detection
    lam0_b0 = double(0),
    lam0_b = double(1),
    
    # previous capture
    alpha2_b0 = double(0),
    alpha2_b = double(1),
    
    # exponential decay
    alpha1_b0 = double(0),
    alpha1_b = double(1),
    
    # individual data
    # scalars
    sex = double(0),          # sex[i]
    ret = double(0),          # det.ret[i, t]
    pil = double(0),          # det.pil[i, t]
    z = double(0),            # z[i, t]
    prev.cap = double(0),     # prev.cap[i, k, t]
    trap.deaths = double(0),  # trap.deaths[i, k ,t]
    
    # vectors
    s = double(1),            # [2] - s[i, 1:2, t]
    trap.op = double(1),      # [J] trap.op[1:J, k, t, site[i]]
    
    # scalar constants
    J = integer(0),            # J
    
    # trap coordinates - matrix [36, 2, 1]
    trap.coords = double(2) # trap.coords[1:J, 1:2, site[i]]
    
  ) {
    
    # declare data types
    p <- nimNumeric(length = J + 1, value = 0.0)
    eta <- nimNumeric(length = J, value = 0.0)
    eta.denom <- 1.0
    p.sum <- 0.0       # for subtracting, "trap 37"
    
    # detection
    # alpha2 - previous capture effect
    alpha2 <- alpha2_b0 + 
      
      alpha2_b[1] * sex + 
      alpha2_b[2] * ret + 
      alpha2_b[3] * pil
    
    # alpha1 - distance decay
    # we want this to be between zero and 1
    # we'll make it negative later
    logit_alpha1 <- alpha1_b0 + 
      
      alpha1_b[1] * sex + 
      alpha1_b[2] * ret + 
      alpha1_b[3] * pil
    
    alpha1 <- 1 / (1 + exp(-logit_alpha1))
    
    # lam0 - baseline hazard of detection [i, k, t]
    lam0 <- exp(
      
      lam0_b0 + 
        
        lam0_b[1] * sex + 
        lam0_b[2] * ret + 
        lam0_b[3] * pil + 
        
        alpha2 * prev.cap
      
    )
    
    # loop over traps [J]
    for (j in 1:J) {
      
      # trap calculations
      # d - distances between s and each trap j
      dx <- s[1] - trap.coords[j, 1]
      dy <- s[2] - trap.coords[j, 2]
      d <- sqrt(dx * dx + dy * dy)
      
      # eta - un-normalized probability 
      eta[j] <- lam0 * exp(-alpha1 * d) *
        
        # inclusion (1 if state == 2, 0 otherwise)
        z *
        
        # trap operation
        trap.op[j] *
        
        # trap deaths
        trap.deaths
      
      # add eta in the denominator to sum over all traps
      eta.denom <- eta.denom + eta[j]
      
    } # J
    
    # normalize probabilities
    for (j in 1:J) {
      
      # p - normalized probabilities for categorical likelihood
      p[j] <- eta[j] / eta.denom
      
      # increment p to the p.sum
      p.sum <- p.sum + p[j]
      
    }
    
    # probability of not being captured as the complement of all trap-specific probs
    p[J + 1] <- 1.0 - p.sum
    
    # return type (vector) - [J + 1]
    returnType(double(1))
    
    return(p)
    
  }
  
)