# =============================================================================
#  Simulation des mathematischen Pendels
#  Vergleich: exakte (numerische) Lösung  <->  Kleinwinkelnäherung
# =============================================================================
#
#  Bewegungsgleichung des mathematischen Pendels:
#
#        theta''  +  (g / l) * sin(theta)  =  0
#
#  Kleinwinkelnäherung (sin(theta) ≈ theta):
#
#        theta(t) = theta0 * cos(omega * t)     mit  omega = sqrt(g / l)
#        T0       = 2 * pi * sqrt(l / g)
#
#  Dieses Programm löst die Gleichung MIT dem Sinus numerisch (also ohne
#  Näherung) und vergleicht das Ergebnis mit der Kleinwinkelnäherung.
#
#  Bezeichnungen (wie in der Arbeit):
#     theta      Auslenkungswinkel
#     theta_dot  Winkelgeschwindigkeit  (= Ableitung von theta nach der Zeit)
#     omega      Kreisfrequenz sqrt(g / l)  (NICHT die Winkelgeschwindigkeit!)
#
#  Starten: In VS Code einfach auf "Run" klicken.
#  Ergebnis: zwei Grafiken, die sich in eigenen Fenstern öffnen, dazu eine
#  Kontrolltabelle im Terminal. Ist ein Fenster kleiner als die Grafik, kann
#  man darin scrollen (Mausrad; mit gedrückter Umschalttaste seitwärts).
#  Gespeichert wird nichts automatisch: Mit dem Disketten-Symbol im
#  Grafikfenster können Sie jede Grafik selbst als PNG oder PDF speichern.
# =============================================================================


# =============================================================================
#  EINSTELLUNGEN  –  hier dürfen Sie Werte ändern
# =============================================================================

G = 9.81          # Erdbeschleunigung g in m/s²

# Masse und Länge werden beim Start im Terminal abgefragt. Drückt man dort
# nur Enter, werden diese Standardwerte verwendet:
MASSE_STANDARD = 0.0240    # Masse m der Punktmasse in kg
LAENGE_STANDARD = 15   # Pendellänge l in m

# Startwinkel (in Grad) für Grafik 1 (Zeitverlauf, eine kleine Grafik pro Winkel)
STARTWINKEL_ZEITVERLAUF = [5, 10, 20, 30, 60, 90]

# Wie viele Schwingungen (gemessen in T0) in Grafik 1 gezeigt werden
ANZAHL_SCHWINGUNGEN = 5

# Winkelbereich (in Grad) für Grafik 2 (Periodendauer in Abhängigkeit vom Startwinkel)
WINKEL_MIN = 1
WINKEL_MAX = 90
WINKEL_SCHRITT = 0.1  # Schrittweite in Grad (kleiner = genauere Kurve, aber langsamer)

# Bis zu diesem Winkel (in Grad) lasse ich die Kleinwinkelnäherung gelten.
# Dieser Bereich wird in Grafik 2 farbig hinterlegt.
GUELTIGKEITSGRENZE = 10

# Startwinkel (in Grad) für die Tabelle. Sie wird im Terminal ausgegeben und
# zusätzlich als Grafik 3 gezeichnet. Standard: dieselben Winkel wie in
# Grafik 1. Wer andere Winkel möchte, schreibt stattdessen eine eigene Liste
# hin, z. B.  TABELLEN_WINKEL = [1, 5, 10, 30, 60, 90]
TABELLEN_WINKEL = STARTWINKEL_ZEITVERLAUF

# Farben (passend zu den anderen Grafiken der Arbeit)
FARBE_SIMULATION = "#E62222"
FARBE_NAEHERUNG = "#4E6D45"
FARBE_HERVORHEBUNG = "#204885FF"

# Grösse der Grafiken in cm. Die Grafiken behalten diese Grösse immer; ist
# das Fenster kleiner, erscheinen Bildlaufleisten zum Scrollen.
# Jeder einzelne Graph hat seine eigene Legende und Achsenbeschriftung, damit
# man ihn für sich allein (z. B. per Screenshot) verwenden kann.
GRAFIK_BREITE_CM = 20             # Breite beider Grafiken
HOEHE_PRO_ZEITGRAFIK_CM = 8       # Höhe JEDES Graphen in Grafik 1 (Zeitverlauf),
                                  # inklusive Legende und Achsenbeschriftung
HOEHE_PRO_PERIODENGRAFIK_CM = 11  # Höhe JEDES der beiden Graphen in Grafik 2
HOEHE_PRO_TABELLENZEILE_CM = 0.9  # Höhe jeder Zeile in Grafik 3 (Tabelle);
                                  # das Bild wächst mit der Anzahl Winkel mit
ABSTAND_ZWISCHEN_GRAFIKEN_CM = 2  # leerer Abstand zwischen zwei Rahmen

# Rahmen um jeden Graphen (mit Überschrift, Legende und Beschriftung).
# Innerhalb einer Grafik sind alle Rahmen genau gleich gross, und in beiden
# Grafiken gleich breit. So lassen sich alle Graphen gleichmässig ausschneiden.
RAHMEN_ANZEIGEN = True            # True = Rahmen zeichnen, False = keine Rahmen
RAHMEN_FARBE = "black"
RAHMEN_LINIENBREITE = 1.0         # in Punkt
RAHMEN_INNENABSTAND_CM = 0.5      # Platz zwischen Rahmen und Inhalt
RAHMEN_AUSSENRAND_CM = 0.3        # Platz zwischen Rahmen und Bildrand

# Vergrösserung der Anzeige im Fenster (1 = Originalgrösse in cm).
# Mit 2 wird alles doppelt so gross und doppelt so fein gezeichnet; das hilft,
# wenn Sie Screenshots machen. Die Qualität beim Speichern hängt davon nicht ab.
ANZEIGE_ZOOM = 1

# Darstellung
SCHRIFTGROESSE = 15     # Grundschriftgrösse in Punkt
LINIENBREITE = 2.5      # Linienbreite der Kurven
DPI = 900               # Auflösung, wenn Sie eine Grafik als PNG speichern
                        # (gilt NICHT für die Anzeige im Fenster und für Screenshots)


# =============================================================================
#  BIBLIOTHEKEN LADEN
# =============================================================================
# numpy      : rechnen mit Zahlenlisten (Arrays), sin, cos, pi, ...
# matplotlib : Grafiken zeichnen
# scipy      : solve_ivp (numerisches Lösen von Differentialgleichungen)
#              und ellipk (elliptisches Integral, nur zur Kontrolle)
# tkinter    : Fenster mit Bildlaufleisten (gehört fest zu Python dazu)

import ctypes
import sys
import tkinter as tk

import numpy as np
import matplotlib
from matplotlib import font_manager
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from scipy.integrate import solve_ivp
from scipy.special import ellipk


# =============================================================================
#  AUSSEHEN DER GRAFIKEN EINSTELLEN
# =============================================================================
# Diese Einstellungen gelten für alle Grafiken, die danach gezeichnet werden.
#
# Schriften passend zur LaTeX-Vorlage (VA_Grundraster.tex):
#  - Text: Die Arbeit verwendet "STIX Two Text". Ist diese Schrift auf dem
#    Computer installiert, wird sie verwendet. Sonst nehmen wir "STIXGeneral",
#    die bei matplotlib immer dabei ist. Das ist die Vorgängerversion von
#    STIX Two und sieht fast gleich aus.
#  - Formeln: Die Vorlage ändert die Formelschrift nicht, LaTeX setzt Formeln
#    also in der Standardschrift Computer Modern. Dasselbe tun wir hier ("cm").
#    Alles, was in $...$ steht (z. B. $\theta_0$, $T_0$, $t$), erscheint
#    darum genau so wie die Formeln im Text der Arbeit.

vorhandene_schriften = {s.name for s in font_manager.fontManager.ttflist}
if "STIX Two Text" in vorhandene_schriften:
    TEXTSCHRIFT = "STIX Two Text"
else:
    TEXTSCHRIFT = "STIXGeneral"

matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": [TEXTSCHRIFT],          # Text wie in der Arbeit
    "mathtext.fontset": "cm",             # Formeln in Computer Modern (LaTeX-Standard)
    "font.size": SCHRIFTGROESSE,
    "axes.labelsize": SCHRIFTGROESSE,
    "axes.titlesize": SCHRIFTGROESSE,
    "xtick.labelsize": SCHRIFTGROESSE - 1,
    "ytick.labelsize": SCHRIFTGROESSE - 1,
    "legend.fontsize": SCHRIFTGROESSE - 1,
    "lines.linewidth": LINIENBREITE,
    "axes.linewidth": 1.2,                # Achsen etwas kräftiger
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
    "axes.spines.top": False,             # Rahmen oben weglassen
    "axes.spines.right": False,           # Rahmen rechts weglassen
    "axes.grid": True,                    # dezentes Gitter
    "grid.alpha": 0.3,
    # Diese drei Einstellungen gelten, wenn Sie eine Grafik im Fenster über
    # das Disketten-Symbol speichern:
    # Anzeige im Fenster: Windows rechnet bei 100 % Skalierung mit 96 Pixeln
    # pro Zoll. So erscheint 1 cm der Grafik auf dem Bildschirm etwa 1 cm gross.
    "figure.dpi": 96 * ANZEIGE_ZOOM,
    "savefig.dpi": DPI,                   # PNG mit der oben eingestellten Auflösung
    "savefig.bbox": "tight",              # keinen unnötigen weissen Rand
    "pdf.fonttype": 42,                   # Schrift im PDF als echte Schrift einbetten
})


# =============================================================================
#  SCHRITT 0: Masse und Länge im Terminal abfragen
# =============================================================================
# input() wartet, bis man im Terminal etwas eintippt und Enter drückt.
# Die Funktion unten prüft die Eingabe: Sie erlaubt Komma oder Punkt als
# Dezimalzeichen, verlangt eine positive Zahl und fragt sonst noch einmal.

def frage_zahl(frage, standardwert, einheit):
    while True:
        eingabe = input(f"{frage} in {einheit} [Enter = {standardwert:g}]: ").strip()
        if eingabe == "":
            return standardwert                     # nur Enter -> Standardwert
        try:
            zahl = float(eingabe.replace(",", "."))  # "2,5" -> 2.5
        except ValueError:
            print("  Das ist keine Zahl. Bitte noch einmal.")
            continue
        if zahl <= 0:
            print("  Bitte eine Zahl grösser als 0 eingeben.")
            continue
        return zahl


print("Mathematisches Pendel – bitte Werte eingeben")
MASSE = frage_zahl("Masse m der Punktmasse", MASSE_STANDARD, "kg")
LAENGE = frage_zahl("Pendellänge l", LAENGE_STANDARD, "m")
print(f"Gerechnet wird mit m = {MASSE:g} kg, l = {LAENGE:g} m, g = {G:g} m/s²")
print()


# =============================================================================
#  SCHRITT 1: Grundgrössen aus der Kleinwinkelnäherung
# =============================================================================

omega = np.sqrt(G / LAENGE)            # Kreisfrequenz omega = sqrt(g/l) in 1/s
T0 = 2 * np.pi * np.sqrt(LAENGE / G)   # Periodendauer der Näherung in s



# =============================================================================
#  SCHRITT 2: Die Pendelgleichung als System erster Ordnung
# =============================================================================
# Herleitung über die Kräfte (Newton: Masse mal Beschleunigung = Kraft):
#
#   Rückstellkraft entlang der Kreisbahn:   F = -m * g * sin(theta)
#   Bahnbeschleunigung der Punktmasse:      a = l * theta''
#   Newton:                         m * l * theta'' = -m * g * sin(theta)
#
# Teilt man durch m * l, kürzt sich die Masse heraus – und zwar für JEDEN
# Winkel, auch für grosse, denn sin(theta) steht auf beiden Seiten nicht im
# Weg: m kommt links und rechts genau einmal als Faktor vor.
#
#                                    theta'' = -(g/l) * sin(theta)
#
# Im Code rechnen wir trotzdem mit Kraft und Masse, damit man sieht, wo m
# vorkommt. Ändert man m, bleibt das Ergebnis exakt gleich.
#
# solve_ivp kann nur Gleichungen mit ERSTEN Ableitungen lösen. Deshalb wird
# die Gleichung zweiter Ordnung in zwei Gleichungen erster Ordnung aufgeteilt:
#
#     theta'      = theta_dot                    (Winkel ändert sich mit theta_dot)
#     theta_dot'  = F / (m * l)                  (das ist die Pendelgleichung)
#
# Der "Zustand" des Pendels zu jedem Zeitpunkt besteht also aus zwei Zahlen:
#     zustand = [theta, theta_dot]
#
# Die folgende Funktion bekommt die Zeit t und den aktuellen Zustand und gibt
# zurück, wie schnell sich die beiden Grössen gerade ändern.

def pendel_gleichung(t, zustand):
    theta, theta_dot = zustand                     # Zustand in seine zwei Teile zerlegen
    rueckstellkraft = -MASSE * G * np.sin(theta)   # Kraft F in N
    d_theta = theta_dot                            # Ableitung des Winkels
    d_theta_dot = rueckstellkraft / (MASSE * LAENGE)  # Ableitung der Winkelgeschwindigkeit
    return [d_theta, d_theta_dot]


# =============================================================================
#  SCHRITT 3: Hilfsfunktion zum Lösen der Gleichung
# =============================================================================
# Genauigkeit: rtol und atol sind die erlaubten Fehler pro Rechenschritt
# (relativ und absolut). Sehr kleine Werte = sehr genaue Lösung.
# "DOP853" ist ein Runge-Kutta-Verfahren 8. Ordnung, das sich für hohe
# Genauigkeit besonders gut eignet.

RTOL = 1e-11
ATOL = 1e-12


def simuliere(theta0_grad, t_ende, t_punkte=None, ereignisse=None):
    """Löst die Pendelgleichung für den Startwinkel theta0_grad (in Grad)
    von t = 0 bis t = t_ende (in s). Das Pendel startet in Ruhe."""
    theta0 = np.radians(theta0_grad)   # solve_ivp rechnet im Bogenmass
    startzustand = [theta0, 0.0]       # [Startwinkel, Startgeschwindigkeit = 0]
    return solve_ivp(
        pendel_gleichung,              # welche Gleichung
        (0.0, t_ende),                 # von wann bis wann
        startzustand,                  # Anfangsbedingungen
        method="DOP853",               # Lösungsverfahren
        t_eval=t_punkte,               # Zeitpunkte, zu denen wir Werte wollen
        events=ereignisse,             # Ereignisse, die erkannt werden sollen
        rtol=RTOL,
        atol=ATOL,
    )


# =============================================================================
#  SCHRITT 4: Periodendauer aus der Simulation bestimmen
# =============================================================================
# Idee: Wir lassen solve_ivp die Zeitpunkte suchen, an denen das Pendel durch
# die Ruhelage (theta = 0) geht, und zwar immer in derselben Richtung
# (von positiven zu negativen Winkeln). Die Zeit zwischen zwei solchen
# Durchgängen ist genau eine Periodendauer T.
#
# solve_ivp nennt so etwas ein "Ereignis" (event): eine Funktion, deren
# Nullstellen gesucht werden. Hier ist das einfach der Winkel theta selbst.

def nulldurchgang(t, zustand):
    return zustand[0]              # = theta; Ereignis, wenn theta = 0


nulldurchgang.direction = -1       # nur Durchgänge von + nach - zählen


def periodendauer_simulation(theta0_grad):
    """Gibt die Periodendauer T (in s) für den Startwinkel theta0_grad zurück."""
    # Wir rechnen sicherheitshalber 5 * T0 lang. Das reicht für Startwinkel
    # bis weit über 90° (bei 90° ist T nur etwa 1.18 * T0).
    loesung = simuliere(theta0_grad, 5 * T0, ereignisse=nulldurchgang)
    durchgaenge = loesung.t_events[0]          # Zeitpunkte der Nulldurchgänge
    return durchgaenge[1] - durchgaenge[0]     # Abstand = eine Periode


# =============================================================================
#  SCHRITT 5: Exakte Periodendauer (nur zur Kontrolle)
# =============================================================================
# Für das Pendel gibt es eine exakte Formel mit dem vollständigen
# elliptischen Integral erster Art K(m):
#
#     T = 4 * sqrt(l/g) * K(m)      mit   m = sin²(theta0 / 2)
#
# Achtung: scipy.special.ellipk erwartet genau dieses m (nicht k = sin(theta0/2)).
# Damit prüfen wir, ob die Simulation richtig rechnet.

def periodendauer_exakt(theta0_grad):
    m = np.sin(np.radians(theta0_grad) / 2) ** 2
    return 4 * np.sqrt(LAENGE / G) * ellipk(m)


# =============================================================================
#  SCHRITT 6: GRAFIK 1 – Zeitverlauf theta(t) für mehrere Startwinkel
# =============================================================================

print("Berechne Grafik 1 (Zeitverlauf) ...")

t_ende = ANZAHL_SCHWINGUNGEN * T0
t = np.linspace(0, t_ende, 2000)   # 2000 Zeitpunkte -> glatte Kurven

CM = 1 / 2.54                      # matplotlib rechnet in Zoll: 1 cm = 1/2.54 Zoll

# tight_layout erwartet Abstände als Vielfaches der Schriftgrösse.
# Umrechnung: 1 cm = 72/2.54 Punkt, geteilt durch die Schriftgrösse in Punkt.
def in_schriftgroessen(cm):
    return cm * CM * 72 / SCHRIFTGROESSE


# Abstand zwischen zwei Graphen: sichtbarer Abstand zwischen den Rahmen plus
# auf beiden Seiten der Platz zwischen Rahmen und Inhalt
ABSTAND = in_schriftgroessen(ABSTAND_ZWISCHEN_GRAFIKEN_CM + 2 * RAHMEN_INNENABSTAND_CM)
# Rand um die ganze Grafik: Aussenrand plus Platz zwischen Rahmen und Inhalt
RAND = in_schriftgroessen(RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM)


def rahmen_zeichnen(figur, achsen_liste):
    """Zeichnet um jeden Graphen (Achse mit Überschrift, Legende und
    Beschriftung) einen Rahmen. Alle Rahmen einer Grafik sind gleich gross."""
    if not RAHMEN_ANZEIGEN:
        return

    # Einmal "probeweise" zeichnen, damit matplotlib weiss, wie viel Platz
    # Beschriftungen und Legenden brauchen.
    figur.draw_without_rendering()

    breite_zoll, hoehe_zoll = figur.get_size_inches()
    innen = RAHMEN_INNENABSTAND_CM * CM / hoehe_zoll     # als Anteil der Bildhöhe
    rand = RAHMEN_AUSSENRAND_CM * CM / breite_zoll       # als Anteil der Bildbreite

    # Platz, den jeder Graph samt Beschriftung braucht (als Anteil der Bildgrösse)
    bereiche = [ax.get_tightbbox().transformed(figur.transFigure.inverted())
                for ax in achsen_liste]

    # Alle Rahmen gleich hoch: so hoch wie der höchste Graph plus Innenabstand
    rahmen_hoehe = max(b.height for b in bereiche) + 2 * innen

    for b in bereiche:
        mitte_y = (b.y0 + b.y1) / 2                      # Rahmen mittig um den Graphen
        figur.patches.append(Rectangle(
            (rand, mitte_y - rahmen_hoehe / 2),          # linke untere Ecke
            1 - 2 * rand, rahmen_hoehe,                  # Breite, Höhe
            transform=figur.transFigure, fill=False,
            edgecolor=RAHMEN_FARBE, linewidth=RAHMEN_LINIENBREITE,
        ))


def kopfzeile(figur, ax, titel, mit_legende=True):
    """Schreibt über einen Graphen eine fette Überschrift und darunter die
    Legende. Beides beginnt am linken Innenrand des Rahmens, damit auch lange
    Überschriften sicher in den Rahmen passen und alle Graphen gleich aussehen."""
    # linker Innenrand des Rahmens, als Anteil der Bildbreite
    links = (RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM) * CM / figur.get_size_inches()[0]
    # x-Position im Bild, y-Position knapp über der Achse
    position = blended_transform_factory(figur.transFigure, ax.transAxes)
    legende = ax.legend(
        handles=None if mit_legende else [],   # [] = nur Überschrift, keine Einträge
        loc="lower left", bbox_to_anchor=(links, 1.02), bbox_transform=position,
        ncol=2, frameon=False, borderaxespad=0, borderpad=0, alignment="left",
        title=titel, title_fontproperties={"weight": "bold", "size": SCHRIFTGROESSE},
    )
    legende.get_title().set_color(FARBE_HERVORHEBUNG)

anzahl = len(STARTWINKEL_ZEITVERLAUF)
gesamthoehe_1 = (HOEHE_PRO_ZEITGRAFIK_CM * anzahl
                 + ABSTAND_ZWISCHEN_GRAFIKEN_CM * (anzahl - 1))
fig1 = Figure(figsize=(GRAFIK_BREITE_CM * CM, gesamthoehe_1 * CM))
achsen = fig1.subplots(
    anzahl, 1,                     # "anzahl" Grafiken untereinander, 1 Spalte
    sharex=True,                   # alle teilen sich die Zeitachse
)
achsen = np.atleast_1d(achsen)     # damit es auch mit nur einem Winkel klappt

for ax, theta0_grad in zip(achsen, STARTWINKEL_ZEITVERLAUF):
    # a) Numerische Lösung der echten Gleichung
    loesung = simuliere(theta0_grad, t_ende, t_punkte=t)
    theta_sim_grad = np.degrees(loesung.y[0])   # y[0] = theta, y[1] = theta_dot

    # b) Kleinwinkelnäherung theta(t) = theta0 * cos(omega * t)
    theta_naeh_grad = theta0_grad * np.cos(omega * t)

    # c) Zeichnen: zuerst die Näherung (gestrichelt), dann die Simulation
    ax.plot(t, theta_naeh_grad, color=FARBE_NAEHERUNG, linestyle="--",
            label=r"Kleinwinkelnäherung $\theta_0 \cos(\omega t)$")
    ax.plot(t, theta_sim_grad, color=FARBE_SIMULATION,
            label="Simulation (exakte Gleichung)")

    # Legende oberhalb JEDES Graphen, mit dem Startwinkel als Überschrift.
    # So ist jeder Graph auch allein (als Screenshot) verständlich.
    kopfzeile(fig1, ax, rf"Startwinkel $\theta_0$ = {theta0_grad}°   "
                        rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)")

    # Achsenbeschriftung unter JEDEM Graphen
    ax.set_ylabel(r"Auslenkung $\theta$ in °")
    ax.set_xlabel(r"Zeit $t$ in s")
    ax.tick_params(labelbottom=True)    # Zahlen an der Zeitachse bei jedem Graphen
    ax.set_xlim(0, t_ende)
    ax.set_ylim(-1.3 * theta0_grad, 1.3 * theta0_grad)
    ax.axhline(0, color="black", linewidth=0.8)   # Nulllinie

# Zweimal anordnen: Beim ersten Mal verschieben sich die Legenden noch,
# beim zweiten Mal passt alles sicher in den Rahmen.
for _ in range(2):
    fig1.tight_layout(pad=RAND, h_pad=ABSTAND)
fig1.align_ylabels(achsen)
rahmen_zeichnen(fig1, achsen)


# =============================================================================
#  SCHRITT 7: GRAFIK 2 – Periodendauer in Abhängigkeit vom Startwinkel
# =============================================================================

print("Berechne Grafik 2 (Periodendauer) ...")

# Liste aller Startwinkel, z. B. 1°, 2°, ..., 90°
winkel = np.arange(WINKEL_MIN, WINKEL_MAX + WINKEL_SCHRITT / 2, WINKEL_SCHRITT)

# Für jeden Startwinkel eine eigene Simulation durchführen
T_sim = np.array([periodendauer_simulation(w) for w in winkel])

# Abweichung von T0 in Prozent: wie viel länger ist die echte Periode?
abweichung_prozent = (T_sim - T0) / T0 * 100

gesamthoehe_2 = 2 * HOEHE_PRO_PERIODENGRAFIK_CM + ABSTAND_ZWISCHEN_GRAFIKEN_CM
fig2 = Figure(figsize=(GRAFIK_BREITE_CM * CM, gesamthoehe_2 * CM))
ax_oben, ax_unten = fig2.subplots(2, 1, sharex=True)

for ax in (ax_oben, ax_unten):
    # Gültigkeitsbereich der Kleinwinkelnäherung leicht farbig hinterlegen
    ax.axvspan(0, GUELTIGKEITSGRENZE, color=FARBE_HERVORHEBUNG, alpha=0.12,
               linewidth=0)
    ax.axvline(GUELTIGKEITSGRENZE, color=FARBE_HERVORHEBUNG, linewidth=1.2,
               linestyle=":")

# --- obere Grafik: Periodendauer ---
ax_oben.plot(winkel, T_sim, color=FARBE_SIMULATION,
             label="Simulation (exakte Gleichung)")
ax_oben.axhline(T0, color=FARBE_NAEHERUNG, linestyle="--",
                label=rf"Kleinwinkelnäherung $T_0$ = {T0:.4f} s")
ax_oben.set_ylabel(r"Periodendauer $T$ in s")
ax_oben.set_xlabel(r"Startwinkel $\theta_0$ in °")   # Beschriftung auch unter dem oberen Graphen
ax_oben.tick_params(labelbottom=True)                 # Zahlen an der x-Achse anzeigen

# Legende oberhalb der oberen Grafik (nicht im Graphen), Einträge nebeneinander,
# mit einer Überschrift, damit der Graph auch allein verständlich ist
kopfzeile(fig2, ax_oben, rf"Periodendauer in Abhängigkeit vom Startwinkel   "
                        rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)")

# --- untere Grafik: Abweichung in Prozent ---
ax_unten.plot(winkel, abweichung_prozent, color=FARBE_SIMULATION)
ax_unten.set_ylabel(r"Abweichung $(T - T_0)/T_0$ in %")
ax_unten.set_xlabel(r"Startwinkel $\theta_0$ in °")
ax_unten.set_xlim(0, WINKEL_MAX)
ax_unten.set_ylim(0, 1.15 * abweichung_prozent.max())   # oben etwas Platz für die Beschriftung
kopfzeile(fig2, ax_unten,
          r"Abweichung der Periodendauer von $T_0$ (gilt für jede Masse und Länge)",
          mit_legende=False)

# Beschriftung des hinterlegten Bereichs (rechts neben der gepunkteten Linie)
ax_unten.text(GUELTIGKEITSGRENZE + 1, 0.95,
              rf"← Kleinwinkelbereich ($\theta_0$ ≤ {GUELTIGKEITSGRENZE}°)",
              transform=ax_unten.get_xaxis_transform(), ha="left", va="top",
              color=FARBE_HERVORHEBUNG)

# Wert an der Gültigkeitsgrenze und am grössten Winkel markieren.
# Beim grössten Winkel steht die Zahl links vom Punkt, sonst rechts davon.
for w_markiert in [GUELTIGKEITSGRENZE, winkel[-1]]:
    if WINKEL_MIN <= w_markiert <= WINKEL_MAX:
        a = np.interp(w_markiert, winkel, abweichung_prozent)
        ax_unten.plot(w_markiert, a, "o", color=FARBE_HERVORHEBUNG, markersize=7,
                      zorder=5)
        rechts = w_markiert < WINKEL_MAX
        ax_unten.annotate(f"{a:.2f} %", (w_markiert, a),
                          xytext=(10 if rechts else -10, 10),
                          textcoords="offset points",
                          ha="left" if rechts else "right",
                          color=FARBE_HERVORHEBUNG, fontweight="bold")

# Zweimal anordnen: Beim ersten Mal verschieben sich die Legenden noch,
# beim zweiten Mal passt alles sicher in den Rahmen.
for _ in range(2):
    fig2.tight_layout(pad=RAND, h_pad=ABSTAND)
fig2.align_ylabels([ax_oben, ax_unten])
rahmen_zeichnen(fig2, [ax_oben, ax_unten])


# =============================================================================
#  SCHRITT 8: Kontrolle mit der exakten Formel und Tabelle ausgeben
# =============================================================================

print()
print(f"Kreisfrequenz omega = {omega:.5f} 1/s,   T0 = {T0:.6f} s")
print()
print("  θ0    T Simulation   T exakt (ellipk)  Unterschied   T länger als T0")
print("  ----  -------------  ----------------  ------------  ---------------")
tabellen_werte = []                           # wird für Grafik 3 weiterverwendet
for w in TABELLEN_WINKEL:
    T_s = periodendauer_simulation(w)
    T_e = periodendauer_exakt(w)
    rel_fehler = abs(T_s - T_e) / T_e * 100   # Sim. vs. exakt in Prozent
    laenger = (T_s - T0) / T0 * 100           # Abweichung von T0 in Prozent
    tabellen_werte.append((w, T_s, T_e, rel_fehler, laenger))
    print(f"  {w:>3}°  {T_s:11.8f} s  {T_e:14.8f} s  {rel_fehler:10.1e} %"
          f"  {laenger:13.4f} %")
print()


# =============================================================================
#  SCHRITT 8b: GRAFIK 3 – dieselbe Tabelle als Bild
# =============================================================================
# Die Tabelle aus dem Terminal wird zusätzlich als Grafik gezeichnet, damit man
# sie wie die anderen Grafiken speichern oder per Screenshot verwenden kann.
# Zeilen bis zur Gültigkeitsgrenze werden wie in Grafik 2 leicht hinterlegt.

def zehnerpotenz(x):
    """Schreibt eine sehr kleine Zahl als z. B. 1.2·10⁻¹⁰ (statt 1.2e-10)."""
    if x == 0:
        return "0"
    exponent = int(np.floor(np.log10(x)))
    return rf"${x / 10**exponent:.1f} \cdot 10^{{{exponent}}}$"


spalten = [
    "Startwinkel\n" r"$\theta_0$",
    "Simulation\n$T$ in s",
    "exakt (ellipk)\n$T$ in s",
    "Sim. – exakt\nin %",
    "$T$ länger als\n$T_0$ in %",
]
zeilen = [[f"{w:g}°", f"{T_s:.6f}", f"{T_e:.6f}", zehnerpotenz(fehler), f"{laenger:.4f}"]
          for w, T_s, T_e, fehler, laenger in tabellen_werte]

# Bildhöhe: Kopfzeile (2 Zeilen hoch) + eine Zeile pro Winkel + etwa 3 cm für
# Überschrift, Rahmen und Ränder
hoehe_3 = (2 + len(zeilen)) * HOEHE_PRO_TABELLENZEILE_CM + 3
fig3 = Figure(figsize=(GRAFIK_BREITE_CM * CM, hoehe_3 * CM))
ax_tabelle = fig3.subplots()
ax_tabelle.axis("off")                        # keine Achsen, nur die Tabelle

# bbox=[0, 0, 1, 1]: Die Tabelle füllt den ganzen Platz des Graphen aus
tabelle = ax_tabelle.table(cellText=zeilen, colLabels=spalten, cellLoc="center",
                           bbox=[0, 0, 1, 1])
tabelle.auto_set_font_size(False)
tabelle.set_fontsize(SCHRIFTGROESSE)

hinterlegt = matplotlib.colors.to_rgba(FARBE_HERVORHEBUNG, 0.12)
for (zeile, spalte), zelle in tabelle.get_celld().items():
    zelle.set_edgecolor("none")               # Zellen ohne Gitterlinien
    if zeile == 0:                            # Kopfzeile: fett und doppelt so hoch
        zelle.set_height(2)
        zelle.get_text().set_fontweight("bold")
    else:
        zelle.set_height(1)
        if tabellen_werte[zeile - 1][0] <= GUELTIGKEITSGRENZE:
            zelle.set_facecolor(hinterlegt)   # Kleinwinkelbereich hinterlegen

# Nur drei waagrechte Linien wie in LaTeX mit booktabs: oben, unter der
# Kopfzeile und unten. Die Kopfzeile ist 2 Einheiten hoch, jede Zeile 1.
einheiten = 2 + len(zeilen)
for y, dicke in [(1, 1.5), (len(zeilen) / einheiten, 0.8), (0, 1.5)]:
    ax_tabelle.axhline(y, color="black", linewidth=dicke)

kopfzeile(fig3, ax_tabelle,
          rf"Periodendauer im Vergleich mit $T_0$ = {T0:.4f} s   "
          rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)",
          mit_legende=False)

for _ in range(2):
    fig3.tight_layout(pad=RAND)
# Tabelle genau so breit wie der Platz innerhalb des Rahmens
innen_links = (RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM) * CM / fig3.get_size_inches()[0]
fig3.subplots_adjust(left=innen_links, right=1 - innen_links)
rahmen_zeichnen(fig3, [ax_tabelle])


# =============================================================================
#  SCHRITT 9: Grafiken in Fenstern mit Bildlaufleisten anzeigen
# =============================================================================
# Normalerweise passt matplotlib eine Grafik an die Fenstergrösse an. Macht man
# das Fenster kleiner, wird alles zusammengedrückt. Deshalb bauen wir hier
# eigene Fenster (mit tkinter): Die Grafik behält immer ihre eingestellte
# Grösse, und wenn das Fenster kleiner ist, kann man scrollen.
#
# Scharfe Darstellung: Windows vergrössert Programme auf Bildschirmen mit
# Skalierung (z. B. 150 %) normalerweise nachträglich. Das Bild wird dabei
# unscharf. Mit SetProcessDpiAwareness sagen wir Windows, dass unser Programm
# selbst in der vollen Auflösung des Bildschirms zeichnet. matplotlib erkennt
# dann die Skalierung und zeichnet die Grafik mit entsprechend mehr Pixeln.
#
# Aufbau eines Fensters:
#   - eine "Leinwand" (tk.Canvas), die scrollen kann
#   - darauf die matplotlib-Grafik in voller Grösse
#   - rechts und unten je eine Bildlaufleiste
#   - unten die Werkzeugleiste von matplotlib (mit dem Disketten-Symbol)

def zeige_in_fenstern(grafiken):
    """Öffnet jede Grafik in einem eigenen, scrollbaren Fenster.
    grafiken ist eine Liste aus Paaren (Fenstertitel, Figur)."""

    # Windows mitteilen, dass wir selbst scharf zeichnen (nur unter Windows)
    if sys.platform == "win32":
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except (AttributeError, OSError):
            pass                        # ältere Windows-Versionen: einfach weiter

    # Ein unsichtbares Hauptfenster hält alle sichtbaren Fenster zusammen.
    hauptfenster = tk.Tk()
    hauptfenster.withdraw()
    offene_fenster = []

    def schliessen(fenster):
        fenster.destroy()
        offene_fenster.remove(fenster)
        if not offene_fenster:          # letztes Fenster zu -> Programm beenden
            hauptfenster.quit()

    for titel, figur in grafiken:
        fenster = tk.Toplevel(hauptfenster)
        fenster.title(titel)
        offene_fenster.append(fenster)

        # Schliessen über das X, die Taste q oder Strg + W
        fenster.protocol("WM_DELETE_WINDOW", lambda f=fenster: schliessen(f))
        fenster.bind("<KeyPress-q>", lambda e, f=fenster: schliessen(f))
        fenster.bind("<Control-w>", lambda e, f=fenster: schliessen(f))

        # Werkzeugleiste unten, darüber der scrollbare Bereich
        bereich = tk.Frame(fenster)
        leinwand = tk.Canvas(bereich, highlightthickness=0, background="white")
        leiste_y = tk.Scrollbar(bereich, orient="vertical", command=leinwand.yview)
        leiste_x = tk.Scrollbar(bereich, orient="horizontal", command=leinwand.xview)
        leinwand.configure(yscrollcommand=leiste_y.set, xscrollcommand=leiste_x.set)

        # Die matplotlib-Grafik in voller Grösse auf die Leinwand legen
        grafik = FigureCanvasTkAgg(figur, master=leinwand)
        grafik_widget = grafik.get_tk_widget()
        leinwand.create_window(0, 0, window=grafik_widget, anchor="nw")
        grafik.draw()

        werkzeuge = NavigationToolbar2Tk(grafik, fenster, pack_toolbar=False)
        werkzeuge.update()

        werkzeuge.pack(side="bottom", fill="x")
        bereich.pack(side="top", fill="both", expand=True)
        leiste_y.pack(side="right", fill="y")
        leiste_x.pack(side="bottom", fill="x")
        leinwand.pack(side="left", fill="both", expand=True)

        # Scrollen mit dem Mausrad (mit Umschalttaste: nach links/rechts)
        fenster.bind("<MouseWheel>", lambda e, l=leinwand:
                     l.yview_scroll(int(-e.delta / 120), "units"))
        fenster.bind("<Shift-MouseWheel>", lambda e, l=leinwand:
                     l.xview_scroll(int(-e.delta / 120), "units"))

        # Fenster einmal anzeigen. Dabei passt matplotlib die Grafik an die
        # Bildschirm-Skalierung an (z. B. 1.5-mal so viele Pixel bei 150 %).
        fenster.update()

        # Grösse der Grafik in Bildschirmpixeln -> so weit kann man scrollen
        breite = grafik_widget.winfo_reqwidth()
        hoehe = grafik_widget.winfo_reqheight()
        leinwand.configure(scrollregion=(0, 0, breite, hoehe))

        # Startgrösse: ganze Grafik, aber höchstens 90 % des Bildschirms
        fenster_breite = min(breite + 25, int(0.9 * fenster.winfo_screenwidth()))
        fenster_hoehe = min(hoehe + 70, int(0.85 * fenster.winfo_screenheight()))
        fenster.geometry(f"{fenster_breite}x{fenster_hoehe}")

    hauptfenster.mainloop()             # wartet, bis alle Fenster geschlossen sind
    hauptfenster.destroy()


# Die Fenster nur öffnen, wenn diese Datei direkt gestartet wird (Run).
if __name__ == "__main__":
    print("Fertig. Die Grafiken sind in eigenen Fenstern geöffnet.")
    print("Scrollen: Mausrad (mit Umschalttaste nach links/rechts) oder Bildlaufleisten.")
    print("Speichern: im Grafikfenster auf das Disketten-Symbol klicken (PNG oder PDF).")
    print("Das Programm endet, sobald alle Grafikfenster geschlossen sind.")
    zeige_in_fenstern([
        ("pendel_zeitverlauf", fig1),
        ("pendel_periodendauer", fig2),
        ("pendel_tabelle", fig3),
    ])
