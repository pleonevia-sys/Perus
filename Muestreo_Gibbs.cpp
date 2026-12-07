#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerVector actualizar_z_cpp(NumericVector datos, 
                               NumericVector mu, 
                               NumericVector sigma2, 
                               NumericVector pi_pesos, 
                               int K_max) {
  int n = datos.size();
  IntegerVector z(n);
  std::vector<double> logp(K_max);
  
  // Bucle optimizado en C++ para todas las observaciones
  for (int i = 0; i < n; i++) {
    double mx = R_NegInf;
    
    for (int k = 0; k < K_max; k++) {
      double d = datos[i] - mu[k];
      logp[k] = std::log(pi_pesos[k] + 1e-300) -
                0.5 * std::log(2.0 * M_PI * sigma2[k]) -
                0.5 * d * d / sigma2[k];
      if (logp[k] > mx) mx = logp[k];
    }
    
    double suma = 0.0;
    for (int k = 0; k < K_max; k++) {
      logp[k] = std::exp(logp[k] - mx);
      suma += logp[k];
    }
    
    double u = R::runif(0.0, 1.0) * suma;
    double acum = 0.0;
    int elegido = K_max - 1;
    
    for (int k = 0; k < K_max; k++) {
      acum += logp[k];
      if (u <= acum) {
        elegido = k;
        break;
      }
    }
    
    // Retornar índice en base 1 para R (1, 2, ..., K_max)
    z[i] = elegido + 1;
  }
  
  return z;
}