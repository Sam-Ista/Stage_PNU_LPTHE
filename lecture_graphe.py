import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import csv

# 1. Charger l'image du graphe
img = mpimg.imread('mon_graphe.png') # Remplacez par le nom de votre fichier
fig, ax = plt.subplots()
ax.imshow(img)

# 2. Étape de calibration (3 clics obligatoires)
plt.title("Cliquez dans l'ordre : Origine (X0,Y0), Max X (X1,Y0), Max Y (X0,Y1)")
cal_pts = plt.ginput(3, timeout=0)

# Entrez ici les vraies valeurs correspondant à vos 3 clics sur le graphe
X0, Y0 = 0.0, 0.0      # Valeurs de l'origine
X1 = 100.0             # Valeur maximale cliquée sur l'axe X
Y1 = 50.0              # Valeur maximale cliquée sur l'axe Y

# 3. Prélèvement des points d'intérêt
plt.title("Cliquez sur vos points d'intérêt (Appuyez sur Entrée pour terminer)")
raw_pts = plt.ginput(n=-1, timeout=0) # n=-1 permet un nombre illimité de clics
plt.close()

# 4. Conversion des pixels en coordonnées réelles
(px_x0, px_y0), (px_x1, _), (_, px_y1) = cal_pts
points_reels = []

for px_x, px_y in raw_pts:
    x = X0 + (px_x - px_x0) * (X1 - X0) / (px_x1 - px_x0)
    y = Y0 + (px_y - px_y0) * (Y1 - Y0) / (px_y1 - px_y0)
    points_reels.append((round(x, 4), round(y, 4)))

# 5. Affichage et export en CSV
print("Points extraits :", points_reels)
with open('points_extraits.csv', 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(['X', 'Y'])
    writer.writerows(points_reels)
