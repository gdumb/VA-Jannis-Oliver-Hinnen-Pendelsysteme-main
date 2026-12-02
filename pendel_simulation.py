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
#  Das Programm löst die Gleichung mit dem Sinus numerisch (ohne Näherung)
#  und vergleicht das Ergebnis mit der Kleinwinkelnäherung.
#
#  Bezeichnungen:
#     theta      Auslenkungswinkel
#     theta_dot  Winkelgeschwindigkeit
#     omega      Kreisfrequenz sqrt(g / l)
# =============================================================================


# =============================================================================
#  EINSTELLUNGEN
# =============================================================================

G = 9.81  # Erdbeschleunigung in m/s²

# Standardwerte, falls bei der Abfrage nur Enter gedrückt wird
MASSE_STANDARD = 0.0240  # Masse m in kg
LAENGE_STANDARD = 0.15  # Pendellänge l in m

# Grafik 1: Startwinkel in Grad und Dauer in Vielfachen von T0
STARTWINKEL_ZEITVERLAUF = [5, 10, 20, 30, 60, 90]
ANZAHL_SCHWINGUNGEN = 5

# Grafik 2: Winkelbereich in Grad
WINKEL_MIN = 1
WINKEL_MAX = 90
WINKEL_SCHRITT = 1

# Grenze in Grad, bis zu der die Kleinwinkelnäherung als gültig gilt
GUELTIGKEITSGRENZE = 10

# Startwinkel in Grad für die Tabelle (Terminal und Grafik 3)
TABELLEN_WINKEL = STARTWINKEL_ZEITVERLAUF

# Farben
FARBE_SIMULATION = "#E62222"
FARBE_NAEHERUNG = "#4E6D45"
FARBE_HERVORHEBUNG = "#204885FF"

# Grössen in cm
GRAFIK_BREITE_CM = 20
HOEHE_PRO_ZEITGRAFIK_CM = 8
HOEHE_PRO_PERIODENGRAFIK_CM = 11
HOEHE_PRO_TABELLENZEILE_CM = 0.9
ABSTAND_ZWISCHEN_GRAFIKEN_CM = 2

# Rahmen um jeden Graphen
RAHMEN_ANZEIGEN = True
RAHMEN_FARBE = "black"
RAHMEN_LINIENBREITE = 1.0
RAHMEN_INNENABSTAND_CM = 0.5
RAHMEN_AUSSENRAND_CM = 0.3

# Darstellung
ANZEIGE_ZOOM = 1
SCHRIFTGROESSE = 15
LINIENBREITE = 2.5
DPI = 900


# =============================================================================
#  BIBLIOTHEKEN
# =============================================================================
# numpy      : Rechnen mit Arrays
# matplotlib : Grafiken
# scipy      : solve_ivp (Differentialgleichungen) und ellipk (elliptisches Integral)
# tkinter    : Fenster mit Bildlaufleisten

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
#  AUSSEHEN DER GRAFIKEN
# =============================================================================
# Schriften passend zur LaTeX-Vorlage: Text in "STIX Two Text" (falls nicht
# installiert: "STIXGeneral"), Formeln in Computer Modern.

vorhandene_schriften = {s.name for s in font_manager.fontManager.ttflist}
if "STIX Two Text" in vorhandene_schriften:
    TEXTSCHRIFT = "STIX Two Text"
else:
    TEXTSCHRIFT = "STIXGeneral"

matplotlib.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": [TEXTSCHRIFT],
        "mathtext.fontset": "cm",
        "font.size": SCHRIFTGROESSE,
        "axes.labelsize": SCHRIFTGROESSE,
        "axes.titlesize": SCHRIFTGROESSE,
        "xtick.labelsize": SCHRIFTGROESSE - 1,
        "ytick.labelsize": SCHRIFTGROESSE - 1,
        "legend.fontsize": SCHRIFTGROESSE - 1,
        "lines.linewidth": LINIENBREITE,
        "axes.linewidth": 1.2,
        "xtick.major.width": 1.2,
        "ytick.major.width": 1.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "figure.dpi": 96 * ANZEIGE_ZOOM,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    }
)


# =============================================================================
#  SCHRITT 0: Masse und Länge abfragen
# =============================================================================


def frage_zahl(frage, standardwert, einheit):
    while True:
        eingabe = input(f"{frage} in {einheit} [Enter = {standardwert:g}]: ").strip()
        if eingabe == "":
            return standardwert
        try:
            zahl = float(eingabe.replace(",", "."))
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
#  SCHRITT 1: Grundgrössen der Kleinwinkelnäherung
# =============================================================================

omega = np.sqrt(G / LAENGE)  # Kreisfrequenz in 1/s
T0 = 2 * np.pi * np.sqrt(LAENGE / G)  # Periodendauer in s


# =============================================================================
#  SCHRITT 2: Die Pendelgleichung als System erster Ordnung
# =============================================================================
# Herleitung über die Kräfte:
#
#   Rückstellkraft entlang der Kreisbahn:   F = -m * g * sin(theta)
#   Bahnbeschleunigung:                     a = l * theta''
#   Newton (m * a = F):                     m * l * theta'' = -m * g * sin(theta)
#
# Division durch m * l ergibt  theta'' = -(g/l) * sin(theta).
# Die Masse kürzt sich für jeden Winkel heraus. Im Code wird trotzdem mit
# Kraft und Masse gerechnet, damit sichtbar ist, wo m vorkommt.
#
# solve_ivp löst nur Gleichungen erster Ordnung. Darum wird die Gleichung
# zweiter Ordnung in zwei Gleichungen aufgeteilt:
#
#     theta'      = theta_dot
#     theta_dot'  = F / (m * l)
#
# Zustand des Pendels:  zustand = [theta, theta_dot]


def pendel_gleichung(t, zustand):
    theta, theta_dot = zustand
    rueckstellkraft = -MASSE * G * np.sin(theta)
    d_theta = theta_dot
    d_theta_dot = rueckstellkraft / (MASSE * LAENGE)
    return [d_theta, d_theta_dot]


# =============================================================================
#  SCHRITT 3: Numerisches Lösen der Gleichung
# =============================================================================
# DOP853: Runge-Kutta-Verfahren 8. Ordnung.
# RTOL / ATOL: erlaubter relativer bzw. absoluter Fehler pro Rechenschritt.

RTOL = 1e-11
ATOL = 1e-12


def simuliere(theta0_grad, t_ende, t_punkte=None, ereignisse=None):
    """Löst die Pendelgleichung für den Startwinkel theta0_grad (in Grad)
    von t = 0 bis t = t_ende (in s). Das Pendel startet in Ruhe."""
    theta0 = np.radians(theta0_grad)
    startzustand = [theta0, 0.0]
    return solve_ivp(
        pendel_gleichung,
        (0.0, t_ende),
        startzustand,
        method="DOP853",
        t_eval=t_punkte,
        events=ereignisse,
        rtol=RTOL,
        atol=ATOL,
    )


# =============================================================================
#  SCHRITT 4: Periodendauer aus der Simulation
# =============================================================================
# Gesucht sind die Zeitpunkte, an denen das Pendel in derselben Richtung
# (von + nach -) durch die Ruhelage theta = 0 geht. Der Abstand zwischen zwei
# solchen Durchgängen ist eine Periodendauer T.


def nulldurchgang(t, zustand):
    return zustand[0]


nulldurchgang.direction = -1


def periodendauer_simulation(theta0_grad):
    """Gibt die Periodendauer T (in s) für den Startwinkel theta0_grad zurück."""
    # 5 * T0 reicht weit über 90° hinaus (bei 90° ist T ≈ 1.18 * T0)
    loesung = simuliere(theta0_grad, 5 * T0, ereignisse=nulldurchgang)
    durchgaenge = loesung.t_events[0]
    return durchgaenge[1] - durchgaenge[0]


# =============================================================================
#  SCHRITT 5: Exakte Periodendauer (Kontrolle)
# =============================================================================
# Exakte Formel mit dem vollständigen elliptischen Integral erster Art K(m):
#
#     T = 4 * sqrt(l/g) * K(m)      mit   m = sin²(theta0 / 2)
#
# scipy.special.ellipk erwartet den Parameter m (nicht k = sin(theta0/2)).


def periodendauer_exakt(theta0_grad):
    m = np.sin(np.radians(theta0_grad) / 2) ** 2
    return 4 * np.sqrt(LAENGE / G) * ellipk(m)


# =============================================================================
#  SCHRITT 6: GRAFIK 1 – Zeitverlauf theta(t) für mehrere Startwinkel
# =============================================================================

print("Berechne Grafik 1 (Zeitverlauf) ...")

t_ende = ANZAHL_SCHWINGUNGEN * T0
t = np.linspace(0, t_ende, 2000)

CM = 1 / 2.54  # 1 cm in Zoll


def in_schriftgroessen(cm):
    return cm * CM * 72 / SCHRIFTGROESSE


ABSTAND = in_schriftgroessen(ABSTAND_ZWISCHEN_GRAFIKEN_CM + 2 * RAHMEN_INNENABSTAND_CM)
RAND = in_schriftgroessen(RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM)


def rahmen_zeichnen(figur, achsen_liste):
    """Zeichnet um jeden Graphen (Achse mit Überschrift, Legende und
    Beschriftung) einen Rahmen. Alle Rahmen einer Grafik sind gleich gross."""
    if not RAHMEN_ANZEIGEN:
        return

    figur.draw_without_rendering()

    breite_zoll, hoehe_zoll = figur.get_size_inches()
    innen = RAHMEN_INNENABSTAND_CM * CM / hoehe_zoll
    rand = RAHMEN_AUSSENRAND_CM * CM / breite_zoll

    bereiche = [
        ax.get_tightbbox().transformed(figur.transFigure.inverted())
        for ax in achsen_liste
    ]

    rahmen_hoehe = max(b.height for b in bereiche) + 2 * innen

    for b in bereiche:
        mitte_y = (b.y0 + b.y1) / 2
        figur.patches.append(
            Rectangle(
                (rand, mitte_y - rahmen_hoehe / 2),
                1 - 2 * rand,
                rahmen_hoehe,
                transform=figur.transFigure,
                fill=False,
                edgecolor=RAHMEN_FARBE,
                linewidth=RAHMEN_LINIENBREITE,
            )
        )


def kopfzeile(figur, ax, titel, mit_legende=True):
    """Schreibt über einen Graphen eine fette Überschrift und darunter die
    Legende. Beides beginnt am linken Innenrand des Rahmens, damit auch lange
    Überschriften sicher in den Rahmen passen und alle Graphen gleich aussehen."""
    links = (
        (RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM)
        * CM
        / figur.get_size_inches()[0]
    )
    position = blended_transform_factory(figur.transFigure, ax.transAxes)
    legende = ax.legend(
        handles=None if mit_legende else [],
        loc="lower left",
        bbox_to_anchor=(links, 1.02),
        bbox_transform=position,
        ncol=2,
        frameon=False,
        borderaxespad=0,
        borderpad=0,
        alignment="left",
        title=titel,
        title_fontproperties={"weight": "bold", "size": SCHRIFTGROESSE},
    )
    legende.get_title().set_color(FARBE_HERVORHEBUNG)


anzahl = len(STARTWINKEL_ZEITVERLAUF)
gesamthoehe_1 = HOEHE_PRO_ZEITGRAFIK_CM * anzahl + ABSTAND_ZWISCHEN_GRAFIKEN_CM * (
    anzahl - 1
)
fig1 = Figure(figsize=(GRAFIK_BREITE_CM * CM, gesamthoehe_1 * CM))
achsen = fig1.subplots(
    anzahl,
    1,
    sharex=True,
)
achsen = np.atleast_1d(achsen)

for ax, theta0_grad in zip(achsen, STARTWINKEL_ZEITVERLAUF):
    # Numerische Lösung der exakten Gleichung
    loesung = simuliere(theta0_grad, t_ende, t_punkte=t)
    theta_sim_grad = np.degrees(loesung.y[0])

    # Kleinwinkelnäherung
    theta_naeh_grad = theta0_grad * np.cos(omega * t)

    ax.plot(
        t,
        theta_naeh_grad,
        color=FARBE_NAEHERUNG,
        linestyle="--",
        label=r"Kleinwinkelnäherung $\theta_0 \cos(\omega t)$",
    )
    ax.plot(
        t, theta_sim_grad, color=FARBE_SIMULATION, label="Simulation (exakte Gleichung)"
    )

    kopfzeile(
        fig1,
        ax,
        rf"Startwinkel $\theta_0$ = {theta0_grad}°   "
        rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)",
    )

    ax.set_ylabel(r"Auslenkung $\theta$ in °")
    ax.set_xlabel(r"Zeit $t$ in s")
    ax.tick_params(labelbottom=True)
    ax.set_xlim(0, t_ende)
    ax.set_ylim(-1.3 * theta0_grad, 1.3 * theta0_grad)
    ax.axhline(0, color="black", linewidth=0.8)

for _ in range(2):
    fig1.tight_layout(pad=RAND, h_pad=ABSTAND)
fig1.align_ylabels(achsen)
rahmen_zeichnen(fig1, achsen)


# =============================================================================
#  SCHRITT 7: GRAFIK 2 – Periodendauer in Abhängigkeit vom Startwinkel
# =============================================================================

print("Berechne Grafik 2 (Periodendauer) ...")

winkel = np.arange(WINKEL_MIN, WINKEL_MAX + WINKEL_SCHRITT / 2, WINKEL_SCHRITT)

T_sim = np.array([periodendauer_simulation(w) for w in winkel])

# Abweichung der echten Periodendauer von T0 in Prozent
abweichung_prozent = (T_sim - T0) / T0 * 100

gesamthoehe_2 = 2 * HOEHE_PRO_PERIODENGRAFIK_CM + ABSTAND_ZWISCHEN_GRAFIKEN_CM
fig2 = Figure(figsize=(GRAFIK_BREITE_CM * CM, gesamthoehe_2 * CM))
ax_oben, ax_unten = fig2.subplots(2, 1, sharex=True)

# Gültigkeitsbereich der Kleinwinkelnäherung hinterlegen
for ax in (ax_oben, ax_unten):
    ax.axvspan(0, GUELTIGKEITSGRENZE, color=FARBE_HERVORHEBUNG, alpha=0.12, linewidth=0)
    ax.axvline(
        GUELTIGKEITSGRENZE, color=FARBE_HERVORHEBUNG, linewidth=1.2, linestyle=":"
    )

# Obere Grafik: Periodendauer
ax_oben.plot(
    winkel, T_sim, color=FARBE_SIMULATION, label="Simulation (exakte Gleichung)"
)
ax_oben.axhline(
    T0,
    color=FARBE_NAEHERUNG,
    linestyle="--",
    label=rf"Kleinwinkelnäherung $T_0$ = {T0:.4f} s",
)
ax_oben.set_ylabel(r"Periodendauer $T$ in s")
ax_oben.set_xlabel(r"Startwinkel $\theta_0$ in °")
ax_oben.tick_params(labelbottom=True)

kopfzeile(
    fig2,
    ax_oben,
    rf"Periodendauer in Abhängigkeit vom Startwinkel   "
    rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)",
)

# Untere Grafik: Abweichung in Prozent
ax_unten.plot(winkel, abweichung_prozent, color=FARBE_SIMULATION)
ax_unten.set_ylabel(r"Abweichung $(T - T_0)/T_0$ in %")
ax_unten.set_xlabel(r"Startwinkel $\theta_0$ in °")
ax_unten.set_xlim(0, WINKEL_MAX)
ax_unten.set_ylim(0, 1.15 * abweichung_prozent.max())
kopfzeile(
    fig2,
    ax_unten,
    r"Abweichung der Periodendauer von $T_0$ (gilt für jede Masse und Länge)",
    mit_legende=False,
)

ax_unten.text(
    GUELTIGKEITSGRENZE + 1,
    0.95,
    rf"← Kleinwinkelbereich ($\theta_0$ ≤ {GUELTIGKEITSGRENZE}°)",
    transform=ax_unten.get_xaxis_transform(),
    ha="left",
    va="top",
    color=FARBE_HERVORHEBUNG,
)

# Werte an der Gültigkeitsgrenze und am grössten Winkel markieren
for w_markiert in [GUELTIGKEITSGRENZE, winkel[-1]]:
    if WINKEL_MIN <= w_markiert <= WINKEL_MAX:
        a = np.interp(w_markiert, winkel, abweichung_prozent)
        ax_unten.plot(
            w_markiert, a, "o", color=FARBE_HERVORHEBUNG, markersize=7, zorder=5
        )
        rechts = w_markiert < WINKEL_MAX
        ax_unten.annotate(
            f"{a:.2f} %",
            (w_markiert, a),
            xytext=(10 if rechts else -10, 10),
            textcoords="offset points",
            ha="left" if rechts else "right",
            color=FARBE_HERVORHEBUNG,
            fontweight="bold",
        )

for _ in range(2):
    fig2.tight_layout(pad=RAND, h_pad=ABSTAND)
fig2.align_ylabels([ax_oben, ax_unten])
rahmen_zeichnen(fig2, [ax_oben, ax_unten])


# =============================================================================
#  SCHRITT 8: Kontrolle mit der exakten Formel (Tabelle im Terminal)
# =============================================================================

print()
print(f"Kreisfrequenz omega = {omega:.5f} 1/s,   T0 = {T0:.6f} s")
print()
print("  θ0    T Simulation   T exakt (ellipk)  Unterschied   T länger als T0")
print("  ----  -------------  ----------------  ------------  ---------------")
tabellen_werte = []
for w in TABELLEN_WINKEL:
    T_s = periodendauer_simulation(w)
    T_e = periodendauer_exakt(w)
    rel_fehler = abs(T_s - T_e) / T_e * 100
    laenger = (T_s - T0) / T0 * 100
    tabellen_werte.append((w, T_s, T_e, rel_fehler, laenger))
    print(
        f"  {w:>3}°  {T_s:11.8f} s  {T_e:14.8f} s  {rel_fehler:10.1e} %"
        f"  {laenger:13.4f} %"
    )
print()


# =============================================================================
#  SCHRITT 8b: GRAFIK 3 – Tabelle als Grafik
# =============================================================================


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
zeilen = [
    [f"{w:g}°", f"{T_s:.6f}", f"{T_e:.6f}", zehnerpotenz(fehler), f"{laenger:.4f}"]
    for w, T_s, T_e, fehler, laenger in tabellen_werte
]

# Kopfzeile (2 Zeilen) + eine Zeile pro Winkel + 3 cm für Überschrift und Ränder
hoehe_3 = (2 + len(zeilen)) * HOEHE_PRO_TABELLENZEILE_CM + 3
fig3 = Figure(figsize=(GRAFIK_BREITE_CM * CM, hoehe_3 * CM))
ax_tabelle = fig3.subplots()
ax_tabelle.axis("off")

tabelle = ax_tabelle.table(
    cellText=zeilen, colLabels=spalten, cellLoc="center", bbox=[0, 0, 1, 1]
)
tabelle.auto_set_font_size(False)
tabelle.set_fontsize(SCHRIFTGROESSE)

# Kopfzeile fett, Zeilen im Kleinwinkelbereich hinterlegt
hinterlegt = matplotlib.colors.to_rgba(FARBE_HERVORHEBUNG, 0.12)
for (zeile, spalte), zelle in tabelle.get_celld().items():
    zelle.set_edgecolor("none")
    if zeile == 0:
        zelle.set_height(2)
        zelle.get_text().set_fontweight("bold")
    else:
        zelle.set_height(1)
        if tabellen_werte[zeile - 1][0] <= GUELTIGKEITSGRENZE:
            zelle.set_facecolor(hinterlegt)

# Drei waagrechte Linien wie in LaTeX (booktabs): oben, unter der Kopfzeile, unten
einheiten = 2 + len(zeilen)
for y, dicke in [(1, 1.5), (len(zeilen) / einheiten, 0.8), (0, 1.5)]:
    ax_tabelle.axhline(y, color="black", linewidth=dicke)

kopfzeile(
    fig3,
    ax_tabelle,
    rf"Periodendauer im Vergleich mit $T_0$ = {T0:.4f} s   "
    rf"($m$ = {MASSE:g} kg, $l$ = {LAENGE:g} m)",
    mit_legende=False,
)

for _ in range(2):
    fig3.tight_layout(pad=RAND)
innen_links = (
    (RAHMEN_AUSSENRAND_CM + RAHMEN_INNENABSTAND_CM) * CM / fig3.get_size_inches()[0]
)
fig3.subplots_adjust(left=innen_links, right=1 - innen_links)
rahmen_zeichnen(fig3, [ax_tabelle])


# =============================================================================
#  SCHRITT 9: Anzeige in scrollbaren Fenstern
# =============================================================================
# Jede Grafik behält ihre eingestellte Grösse; ist das Fenster kleiner, kann
# gescrollt werden. Unter Windows sorgt SetProcessDpiAwareness für eine
# scharfe Darstellung bei Bildschirmskalierung.


def zeige_in_fenstern(grafiken):
    """Öffnet jede Grafik in einem eigenen, scrollbaren Fenster.
    grafiken ist eine Liste aus Paaren (Fenstertitel, Figur)."""

    if sys.platform == "win32":
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except (AttributeError, OSError):
            pass

    hauptfenster = tk.Tk()
    hauptfenster.withdraw()
    offene_fenster = []

    def schliessen(fenster):
        fenster.destroy()
        offene_fenster.remove(fenster)
        if not offene_fenster:
            hauptfenster.quit()

    for titel, figur in grafiken:
        fenster = tk.Toplevel(hauptfenster)
        fenster.title(titel)
        offene_fenster.append(fenster)

        fenster.protocol("WM_DELETE_WINDOW", lambda f=fenster: schliessen(f))
        fenster.bind("<KeyPress-q>", lambda e, f=fenster: schliessen(f))
        fenster.bind("<Control-w>", lambda e, f=fenster: schliessen(f))

        bereich = tk.Frame(fenster)
        leinwand = tk.Canvas(bereich, highlightthickness=0, background="white")
        leiste_y = tk.Scrollbar(bereich, orient="vertical", command=leinwand.yview)
        leiste_x = tk.Scrollbar(bereich, orient="horizontal", command=leinwand.xview)
        leinwand.configure(yscrollcommand=leiste_y.set, xscrollcommand=leiste_x.set)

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

        fenster.bind(
            "<MouseWheel>",
            lambda e, l=leinwand: l.yview_scroll(int(-e.delta / 120), "units"),
        )
        fenster.bind(
            "<Shift-MouseWheel>",
            lambda e, l=leinwand: l.xview_scroll(int(-e.delta / 120), "units"),
        )

        fenster.update()

        breite = grafik_widget.winfo_reqwidth()
        hoehe = grafik_widget.winfo_reqheight()
        leinwand.configure(scrollregion=(0, 0, breite, hoehe))

        # Startgrösse: ganze Grafik, höchstens 90 % bzw. 85 % des Bildschirms
        fenster_breite = min(breite + 25, int(0.9 * fenster.winfo_screenwidth()))
        fenster_hoehe = min(hoehe + 70, int(0.85 * fenster.winfo_screenheight()))
        fenster.geometry(f"{fenster_breite}x{fenster_hoehe}")

    hauptfenster.mainloop()
    hauptfenster.destroy()


if __name__ == "__main__":
    print("Fertig. Die Grafiken sind in eigenen Fenstern geöffnet.")
    print(
        "Scrollen: Mausrad (mit Umschalttaste nach links/rechts) oder Bildlaufleisten."
    )
    print(
        "Speichern: im Grafikfenster auf das Disketten-Symbol klicken (PNG oder PDF)."
    )
    print("Das Programm endet, sobald alle Grafikfenster geschlossen sind.")
    zeige_in_fenstern(
        [
            ("pendel_zeitverlauf", fig1),
            ("pendel_periodendauer", fig2),
            ("pendel_tabelle", fig3),
        ]
    )