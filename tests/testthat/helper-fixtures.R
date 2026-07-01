# Shared fixtures for the LocalVolatilityFit test suite.

# A well-formed European quote set: several maturities, a spread of strikes,
# implied vols following a shallow smile. Includes a `price` column so routes
# that need prices (e.g. Andreasen-Huge) have valid input too.
make_euro_quotes <- function(spot = 100,
                             taus = c(0.1, 0.25, 0.5, 1.0),
                             strikes = seq(70, 130, by = 5),
                             r_d = 0.03, r_f = 0.01,
                             curv = 0.8) {
  rows <- lapply(taus, function(tau) {
    m  <- log(strikes / spot)
    iv <- 0.2 + curv * m^2               # pronounced smile in log-moneyness
    d1 <- (log(spot / strikes) + (r_d - r_f + 0.5 * iv^2) * tau) /
          (iv * sqrt(tau))
    d2 <- d1 - iv * sqrt(tau)
    price <- spot * exp(-r_f * tau) * pnorm(d1) -
             strikes * exp(-r_d * tau) * pnorm(d2)
    data.frame(spot = spot, k = strikes, tau = tau,
               r_d = r_d, r_f = r_f, type = "call",
               implied_volatility = iv, price = price, w = 1)
  })
  do.call(rbind, rows)
}
