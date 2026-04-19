# ============================================================
# FONCTION : Intervalle de confiance de Clopper-Pearson
# ============================================================
# Paramètres :
#   y     : nombre de succès observés
#   n     : taille de l'échantillon
#   alpha : niveau de risque (par défaut 0.05 pour un IC à 95%)
# Retourne : un vecteur c(borne_inf, borne_sup)

ic_clopper_pearson = function(y, n, alpha = 0.05) {
  
  # Borne inférieure : quantile alpha/2 de la loi Beta(y, n-y+1)
  borne_inf = qbeta(alpha / 2,     shape1 = y,     shape2 = n - y + 1)
  
  # Borne supérieure : quantile 1-alpha/2 de la loi Beta(y+1, n-y)
  borne_sup = qbeta(1 - alpha / 2, shape1 = y + 1, shape2 = n - y)
  
  return(c(borne_inf, borne_sup))
}

# test de la fonction:
ic_clopper_pearson(y = 30, n = 100, alpha = 0.05)
# Résultat: environ [0.212, 0.399]

# remarque: on utilise la loi béta qbeta() car c'est la façon la plus simple de 
# calculer clopper-Pearson. (démonstration de cette loi en annexe)


# ============================================================
# FONCTION : Intervalle de confiance de Wald
# ============================================================
# Paramètres :
#   y     : nombre de succès observés
#   n     : taille de l'échantillon
#   alpha : niveau de risque (par défaut 0.05 pour un IC à 95%)
#   correction  : TRUE pour appliquer la correction de continuité
# Retourne : un vecteur c(borne_inf, borne_sup)

ic_wald = function(y, n, alpha = 0.05, correction = FALSE) {
  
  p_hat = y / n                          # Estimation de p
  z     = qnorm(1 - alpha / 2)          # Quantile normal (≈ 1.96 pour alpha=0.05)
  marge = z * sqrt(p_hat * (1 - p_hat) / n)  # Marge d'erreur
  
  # Correction de continuité : on ajoute 1/(2n) à la marge
  if (correction) {
    marge = marge + 1 / (2 * n)
  }
  
  borne_inf = p_hat - marge
  borne_sup = p_hat + marge
  
  return(c(borne_inf, borne_sup))
}

# test de la fonction:
ic_wald(y = 30, n = 100, alpha = 0.05) # Sans correction
# Résultat: environ [0.210, 0.389]
ic_wald(y = 30, n = 100, alpha = 0.05, correction = TRUE) # Avec correction
# Résultat: environ [0.205, 0.394]


# ============================================================
# FONCTION : Intervalle de confiance de Wilson
# ============================================================
# Paramètres :
#   y           : nombre de succès observés
#   n           : taille de l'échantillon
#   alpha       : niveau de risque (par défaut 0.05)
#   correction  : TRUE pour appliquer la correction de continuité
# Retourne : un vecteur c(borne_inf, borne_sup)

ic_wilson = function(y, n, alpha = 0.05, correction = FALSE) {
  
  p_hat = y / n
  z     = qnorm(1 - alpha / 2)
  
  if (!correction) {
    # --- Version sans correction ---
    centre = (p_hat + z^2 / (2*n)) / (1 + z^2 / n)
    marge  = (z * sqrt(p_hat*(1-p_hat)/n + z^2/(4*n^2))) / (1 + z^2/n)
    
    borne_inf = centre - marge
    borne_sup = centre + marge
    
  } else {
    # Cas limite : y = 0 ou y = n
    if (y == 0) {
      borne_inf = 0
      borne_sup = (z^2 + 1) / (n + z^2)
    } else if (y == n) {
      borne_inf = (n - 1 + z^2) / (n + z^2)  
      borne_sup = 1
    } else {
    # --- Version avec correction de continuité ---
    # On protège les expressions sous les racines avec max(..., 0)
    sous_racine_inf = max(z^2 - 2 - 1/n + 4*n*p_hat*(1-p_hat) + (4*p_hat - 2), 0)
    sous_racine_sup = max(z^2 + 2 - 1/n + 4*n*p_hat*(1-p_hat) - (4*p_hat - 2), 0)
    
    # Borne inférieure
    borne_inf = (2*n*p_hat + z^2 - 1 - z * sqrt(z^2 - 2 - 1/n + 4*n*p_hat*(1-p_hat) + (4*p_hat - 2))) / (2*(n + z^2))
    # Borne supérieure
    borne_sup = (2*n*p_hat + z^2 + 1 + z * sqrt(z^2 + 2 - 1/n + 4*n*p_hat*(1-p_hat) - (4*p_hat - 2))) / (2*(n + z^2))
    }
  }
  
  return(c(borne_inf, borne_sup))
}

# test de la fonction:
ic_wilson(y = 30, n = 100, alpha = 0.05) # Sans correction
# Résultat: environ [0.218, 0.395]
ic_wilson(y = 30, n = 100, alpha = 0.05, correction = TRUE) # Avec correction
# Résultat: environ [0.215, 0.402]


# ============================================================
# FONCTION : Intervalle de confiance d'Agresti-Coull
# ============================================================
# Paramètres :
#   y     : nombre de succès observés
#   n     : taille de l'échantillon
#   alpha : niveau de risque (par défaut 0.05)
# Retourne : un vecteur c(borne_inf, borne_sup)

ic_agresti_coull = function(y, n, alpha = 0.05) {
  
  z = qnorm(1 - alpha / 2)
  
  # Paramètres ajustés (on ajoute z²/2 succès et z²/2 échecs)
  n_tilde = n + z^2
  y_tilde = y + z^2 / 2
  p_tilde = y_tilde / n_tilde
  
  # On applique la formule de Wald avec les paramètres ajustés
  marge = z * sqrt(p_tilde * (1 - p_tilde) / n_tilde)
  
  borne_inf = p_tilde - marge
  borne_sup = p_tilde + marge
  
  return(c(borne_inf, borne_sup))
}

# test de la fonction
ic_agresti_coull(y = 30, n = 100, alpha = 0.05)
# Résultat : environ [0.218, 0.396] très proche de Wilson


# ============================================================
# FONCTION : Intervalle de confiance par transformation arc-sinus
# ============================================================
# Paramètres :
#   y     : nombre de succès observés
#   n     : taille de l'échantillon
#   alpha : niveau de risque (par défaut 0.05)
# Retourne : un vecteur c(borne_inf, borne_sup)

ic_arcsinus = function(y, n, alpha = 0.05) {
  
  p_hat = y / n
  z     = qnorm(1 - alpha / 2)
  
  # On transforme p_hat via la fonction arc-sinus
  phi = asin(sqrt(p_hat))         # arcsin(√p_hat)
  marge = z / (2 * sqrt(n))       # z / (2√n)
  
  # On applique sin² pour revenir à l'échelle de p
  borne_inf = sin(phi - marge)^2
  borne_sup = sin(phi + marge)^2
  
  return(c(borne_inf, borne_sup))
}

# test de la fonction:
ic_arcsinus(y = 30, n = 100, alpha = 0.05)
# Résultat : environ [0.214, 0.393]


# ============================================================
# SIMULATION : Comparaison des 5 méthodes
# ============================================================

set.seed(123)          # Pour que les résultats soient reproductibles
N_sim  = 10000        # Nombre de simulations par combinaison (n, p)
alpha  = 0.05         # Niveau de risque

# --- Grille de valeurs à tester ---
valeurs_n = c(10, 30, 50, 100, 500)
valeurs_p = c(0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95)

# --- Tableau pour stocker les résultats ---
resultats = data.frame()

# --- Boucle principale ---
for (n in valeurs_n) {
  for (p in valeurs_p) {
    
    # Vecteurs pour stocker si l'IC contient p (TRUE/FALSE) et la largeur
    couverture_cp  <- numeric(N_sim)
    couverture_w   <- numeric(N_sim)
    couverture_wc  <- numeric(N_sim)  # Wald avec correction
    couverture_wi  <- numeric(N_sim)
    couverture_wic <- numeric(N_sim)  # Wilson avec correction
    couverture_ac  <- numeric(N_sim)
    couverture_arc <- numeric(N_sim)
    
    largeur_cp  <- numeric(N_sim)
    largeur_w   <- numeric(N_sim)
    largeur_wc  <- numeric(N_sim)
    largeur_wi  <- numeric(N_sim)
    largeur_wic <- numeric(N_sim)
    largeur_ac  <- numeric(N_sim)
    largeur_arc <- numeric(N_sim)
    
    for (i in 1:N_sim) {
      
      # On simule un échantillon : y succès sur n essais
      y <- rbinom(1, size = n, prob = p)
      
      # On calcule les 7 intervalles
      ic_cp  <- ic_clopper_pearson(y, n, alpha)
      ic_w   <- ic_wald(y, n, alpha, correction = FALSE)
      ic_wc  <- ic_wald(y, n, alpha, correction = TRUE)
      ic_wi  <- ic_wilson(y, n, alpha, correction = FALSE)
      ic_wic <- ic_wilson(y, n, alpha, correction = TRUE)
      ic_ac  <- ic_agresti_coull(y, n, alpha)
      ic_arc <- ic_arcsinus(y, n, alpha)
      
      # Est-ce que l'IC contient la vraie valeur de p ? (1 = oui, 0 = non)
      couverture_cp[i]  <- (ic_cp[1]  <= p & p <= ic_cp[2])
      couverture_w[i]   <- (ic_w[1]   <= p & p <= ic_w[2])
      couverture_wc[i]  <- (ic_wc[1]  <= p & p <= ic_wc[2])
      couverture_wi[i]  <- (ic_wi[1]  <= p & p <= ic_wi[2])
      couverture_wic[i] <- (ic_wic[1] <= p & p <= ic_wic[2])
      couverture_ac[i]  <- (ic_ac[1]  <= p & p <= ic_ac[2])
      couverture_arc[i] <- (ic_arc[1] <= p & p <= ic_arc[2])
      
      # Largeur de chaque IC
      largeur_cp[i]  <- ic_cp[2]  - ic_cp[1]
      largeur_w[i]   <- ic_w[2]   - ic_w[1]
      largeur_wc[i]  <- ic_wc[2]  - ic_wc[1]
      largeur_wi[i]  <- ic_wi[2]  - ic_wi[1]
      largeur_wic[i]  <- ic_wic[2] - ic_wic[1]
      largeur_ac[i]  <- ic_ac[2]  - ic_ac[1]
      largeur_arc[i] <- ic_arc[2] - ic_arc[1]
    }
    
    # On calcule les moyennes et on les ajoute au tableau
    resultats <- rbind(resultats, data.frame(
      n = n, p = p,
      
      # Taux de couverture (on multiplie par 100 pour avoir un %)
      cov_CP  = mean(couverture_cp)  * 100,
      cov_W   = mean(couverture_w)   * 100,
      cov_WC  = mean(couverture_wc)  * 100,
      cov_Wi  = mean(couverture_wi)  * 100,
      cov_WiC  = mean(couverture_wic) * 100,
      cov_AC  = mean(couverture_ac)  * 100,
      cov_Arc = mean(couverture_arc) * 100,
      
      # Largeur moyenne
      larg_CP  = mean(largeur_cp),
      larg_W   = mean(largeur_w),
      larg_WC  = mean(largeur_wc),
      larg_Wi  = mean(largeur_wi),
      larg_WiC = mean(largeur_wic),
      larg_AC  = mean(largeur_ac),
      larg_Arc = mean(largeur_arc)
    ))
  }
}

# Aperçu des résultats
print(resultats)


# ============================================================
# GRAPHIQUE 1 : Taux de couverture en fonction de p pour un n fixé
# ============================================================

# On choisit un n
n_choisi = 500

# On filtre le tableau pour ce n
donnees = resultats[resultats$n == n_choisi, ]

# Les couleurs et noms de chaque méthode
couleurs = c("blue", "red", "orange", "green", "purple", "pink", "brown")
methodes = c("cov_CP", "cov_W", "cov_WC", "cov_Wi", "cov_WiC", "cov_AC", "cov_Arc")
noms     = c("Clopper-Pearson", "Wald", "Wald+cor", "Wilson", "Wilson+cor", "Agresti-Coull", "Arc-sinus")

# On trace le graphique
plot(donnees$p, donnees[[methodes[1]]],
     type = "b", col = couleurs[1], lwd = 2,
     ylim = c(30, 105), xlab = "Proportion p",
     ylab = "Taux de couverture (%)",
     main = paste("Taux de couverture en fonction de p (n =", n_choisi, ")"))

# On ajoute les autres méthodes
for (i in 2:7) {
  lines(donnees$p, donnees[[methodes[i]]], 
        type = "b", col = couleurs[i], lwd = 2)
}

# Ligne pointillée à 95%
abline(h = 95, lty = 2, col = "black", lwd = 2)

# Légende
legend("bottomright", legend = noms, col = couleurs, lwd = 2, cex = 0.8)


# ============================================================
# GRAPHIQUE 2 : Largeur moyenne en fonction de p pour un n fixé
# ============================================================

# On choisit un n
n_choisi <- 500

# On filtre le tableau pour ce n
donnees <- resultats[resultats$n == n_choisi, ]

# Les couleurs et noms de chaque méthode
couleurs <- c("blue", "red", "orange", "green", "purple", "pink", "brown")
methodes <- c("larg_CP", "larg_W", "larg_WC", "larg_Wi", "larg_WiC", "larg_AC", "larg_Arc")
noms     <- c("Clopper-Pearson", "Wald", "Wald+cor", "Wilson", "Wilson+cor", "Agresti-Coull", "Arc-sinus")

# On trace le graphique
plot(donnees$p, donnees[[methodes[1]]],
     type = "b", col = couleurs[1], lwd = 2,
     ylim = c(0, 0.8), xlab = "Proportion p",
     ylab = "Largeur moyenne de l'IC",
     main = paste("Largeur moyenne en fonction de p (n =", n_choisi, ")"))

# On ajoute les autres méthodes
for (i in 2:7) {
  lines(donnees$p, donnees[[methodes[i]]],
        type = "b", col = couleurs[i], lwd = 2)
}

# Légende
legend("topright", legend = noms, col = couleurs, lwd = 2, cex = 0.8)

  theme_minimal()
  
  
# ============================================================
# GRAPHIQUE 3 : Taux de couverture en fonction de n
#               pour un p fixé
# ============================================================

# On choisit un p
p_choisi <- 0.5   # cas le plus critique

# On filtre le tableau pour ce p
donnees <- resultats[resultats$p == p_choisi, ]

# Les couleurs et noms de chaque méthode
couleurs <- c("blue", "red", "orange", "green", "purple", "pink", "brown")
methodes <- c("cov_CP", "cov_W", "cov_WC", "cov_Wi", "cov_WiC", "cov_AC", "cov_Arc")
noms     <- c("Clopper-Pearson", "Wald", "Wald+cor", "Wilson", "Wilson+cor", "Agresti-Coull", "Arc-sinus")

# On trace le graphique
plot(donnees$n, donnees[[methodes[1]]],
     type = "b", col = couleurs[1], lwd = 2,
     ylim = c(30, 105), xlab = "Taille d'échantillon n",
     ylab = "Taux de couverture (%)",
     main = paste("Taux de couverture en fonction de n (p =", p_choisi, ")"))

# On ajoute les autres méthodes
for (i in 2:7) {
  lines(donnees$n, donnees[[methodes[i]]],
        type = "b", col = couleurs[i], lwd = 2)
}

# Ligne pointillée à 95%
abline(h = 95, lty = 2, col = "black", lwd = 2)

# Légende
legend("bottomright", legend = noms, col = couleurs, lwd = 2, cex = 0.8)

###############################################################################
###############################################################################

# ============================================================
# EXPORT : Taux de couverture - tous les n sur une image
# ============================================================
png("TauxDeCouvertureEnFonctionDeP_tous.png", 
    width = 1200, height = 800, res = 100)

par(mfrow = c(2, 3))  # grille 2 lignes x 3 colonnes

methodes <- c("cov_CP","cov_W","cov_WC","cov_Wi","cov_WiC","cov_AC","cov_Arc")
noms     <- c("Clopper-Pearson","Wald","Wald+cor","Wilson","Wilson+cor","Agresti-Coull","Arc-sinus")
couleurs <- c("blue","red","orange","green","purple","pink","brown")

for (n_choisi in c(10, 30, 50, 100, 500)) {
  donnees <- resultats[resultats$n == n_choisi, ]
  plot(donnees$p, donnees[[methodes[1]]],
       type = "b", col = couleurs[1], lwd = 2,
       ylim = c(30, 105), xlab = "Proportion p",
       ylab = "Taux de couverture (%)",
       main = paste("n =", n_choisi))
  for (i in 2:7) {
    lines(donnees$p, donnees[[methodes[i]]],
          type = "b", col = couleurs[i], lwd = 2)
  }
  abline(h = 95, lty = 2, col = "black", lwd = 2)
}

# Légende dans la 6ème case vide
plot.new()
legend("center", legend = noms, col = couleurs, lwd = 2, cex = 1.1)

dev.off()

# ============================================================
# EXPORT : Largeur moyenne - tous les n sur une image
# ============================================================
png("LargeurMoyenneEnFonctionDeP_tous.png",
    width = 1200, height = 800, res = 100)

par(mfrow = c(2, 3))

methodes_l <- c("larg_CP","larg_W","larg_WC","larg_Wi","larg_WiC","larg_AC","larg_Arc")

for (n_choisi in c(10, 30, 50, 100, 500)) {
  donnees <- resultats[resultats$n == n_choisi, ]
  plot(donnees$p, donnees[[methodes_l[1]]],
       type = "b", col = couleurs[1], lwd = 2,
       ylim = c(0, 0.8), xlab = "Proportion p",
       ylab = "Largeur moyenne",
       main = paste("n =", n_choisi))
  for (i in 2:7) {
    lines(donnees$p, donnees[[methodes_l[i]]],
          type = "b", col = couleurs[i], lwd = 2)
  }
}

plot.new()
legend("center", legend = noms, col = couleurs, lwd = 2, cex = 1.1)

dev.off()
  