# Simulation des mathematischen Pendels

Vertiefungsarbeit Jannis Oliver Hinnen – Pendelsysteme

## Was macht der Code?

Die Bewegung eines mathematischen Pendels wird durch die Gleichung

    θ'' + (g/l) · sin(θ) = 0

beschrieben. Mit der **Kleinwinkelnäherung** sin(θ) ≈ θ erhält man die einfache Lösung

    θ(t) = θ₀ · cos(ω·t)      mit  ω = √(g/l)
    T₀   = 2π · √(l/g)

Diese Näherung gilt aber nur für kleine Winkel. Die echte Gleichung mit dem Sinus lässt sich
nicht von Hand lösen. Das Programm `pendel_simulation.py` löst sie deshalb **numerisch mit dem
Computer** und vergleicht das Ergebnis mit der Kleinwinkelnäherung.

Das Programm

1. simuliert das Pendel für mehrere Startwinkel (einstellbar, z. B. 5°, 30°, 60° und 90°) und
   zeichnet den Verlauf θ(t) zusammen mit der Kleinwinkelnäherung (Grafik 1),
2. bestimmt die Periodendauer T für alle Startwinkel von 1° bis 90° und vergleicht sie mit T₀
   (Grafik 2),
3. kontrolliert die Simulation mit der exakten Formel (elliptisches Integral) und gibt eine
   Tabelle im Terminal aus. Dieselbe Tabelle wird zusätzlich als Bild gezeichnet (Grafik 3),
4. öffnet alle drei Grafiken in eigenen, scrollbaren Fenstern. Gespeichert wird nichts
   automatisch, das machen Sie selbst (siehe unten).

Das Pendel startet immer aus der Ruhe (ohne Anfangsgeschwindigkeit). Masse m und Länge l
werden beim Start abgefragt, g = 9.81 m/s² ist fest eingestellt. Bei l = 1 m folgt zum
Beispiel ω = 3.132 1/s und T₀ = 2.0061 s.

**Bezeichnungen:** Im Code steht `omega` für die Kreisfrequenz √(g/l), so wie in der Arbeit.
Die Winkelgeschwindigkeit (die Ableitung von θ nach der Zeit) heisst `theta_dot`.

## Wie starte ich das Programm?

1. `pendel_simulation.py` in VS Code öffnen.
2. Oben rechts auf **Run** (das Dreieck ▷) klicken.
3. Im Terminal unten fragt das Programm nach der **Masse m in kg** und der **Pendellänge l in m**.
   Zahl eintippen und Enter drücken. Komma oder Punkt sind beide erlaubt (`2,5` oder `2.5`).
   Drückt man nur Enter, gilt der Standardwert (`MASSE_STANDARD` bzw. `LAENGE_STANDARD`).
4. Nach wenigen Sekunden erscheinen im Terminal die Kontrolltabelle und die Meldung „Fertig“.
   Gleichzeitig öffnen sich beide Grafiken in je einem eigenen Fenster
   (`pendel_zeitverlauf` und `pendel_periodendauer`).
5. Das Programm endet, sobald Sie alle Grafikfenster geschlossen haben (X oben rechts,
   Taste **q** oder **Strg + W** im Fenster).

### Fenster und Scrollen

Die Grafiken behalten immer ihre eingestellte Grösse (siehe `GRAFIK_BREITE_CM`,
`HOEHE_PRO_ZEITGRAFIK_CM`, `HOEHE_PRO_PERIODENGRAFIK_CM` und `ABSTAND_ZWISCHEN_GRAFIKEN_CM`).
Macht man ein Fenster kleiner, wird die Grafik nicht zusammengedrückt, sondern es erscheinen
Bildlaufleisten:

- **Mausrad:** nach oben/unten scrollen
- **Umschalttaste + Mausrad:** nach links/rechts scrollen
- oder die Bildlaufleisten rechts und unten mit der Maus ziehen

Die Fenster sind mit `tkinter` gebaut, das fest zu Python gehört. Es muss also nichts
zusätzlich installiert werden.

Jeder einzelne Graph hat seine eigene Überschrift, Legende und Achsenbeschriftung, und zwischen
den Graphen ist genügend Abstand. So kann man jeden Graphen für sich allein ausschneiden oder
per Screenshot verwenden.

### Rahmen

Um jeden Graphen (mit Überschrift, Legende und Beschriftung) ist ein dünner Rahmen gezeichnet:

- Innerhalb einer Grafik sind **alle Rahmen genau gleich gross**.
- In beiden Grafiken sind die Rahmen **gleich breit**. Die Höhe hängt von
  `HOEHE_PRO_ZEITGRAFIK_CM` bzw. `HOEHE_PRO_PERIODENGRAFIK_CM` ab. Stellen Sie beide auf
  denselben Wert, wenn alle Rahmen identisch sein sollen.
- Überschrift und Legende beginnen immer am linken Innenrand des Rahmens.

Für gleichmässige Screenshots einfach entlang des Rahmens ausschneiden. Die Rahmen werden auch
beim Speichern als PNG oder PDF mitgespeichert. Wer sie nicht möchte, setzt
`RAHMEN_ANZEIGEN = False`.

### Bildqualität

- **Im Fenster:** Das Programm zeichnet in der vollen Auflösung des Bildschirms. Auf einem
  4K-Bildschirm mit 150 % Skalierung sind das 144 Pixel pro Zoll. Früher hat Windows ein
  kleineres Bild nachträglich vergrössert, deshalb war es unscharf.
- **Screenshots** können nie schärfer sein als der Bildschirm. Wer für Screenshots mehr Pixel
  braucht, stellt `ANZEIGE_ZOOM` z. B. auf 2: Dann wird alles doppelt so gross und doppelt so
  fein gezeichnet. Man scrollt dann einfach mehr.
- **Beste Qualität:** über das Disketten-Symbol speichern. Als **PDF** ist die Grafik eine
  Vektorgrafik und bei jeder Vergrösserung gestochen scharf. Für LaTeX ist das die beste Wahl.
  Als **PNG** wird mit der Auflösung `DPI` gespeichert. Die Einstellung `DPI` gilt nur hier,
  nicht für das Fenster und nicht für Screenshots.

Benötigt werden nur Python sowie die Pakete `numpy`, `matplotlib` und `scipy`.

### Grafiken speichern

Das Programm speichert keine Dateien. Wenn Sie eine Grafik behalten möchten:

1. Im Grafikfenster in der Werkzeugleiste auf das **Disketten-Symbol** klicken.
2. Ordner und Dateinamen wählen.
3. Unter „Dateityp“ **PNG** oder **PDF** auswählen und speichern.

PNG-Dateien werden dabei mit der Auflösung `DPI` und ohne unnötigen weissen Rand gespeichert. Für LaTeX
eignet sich PDF am besten, weil es sich ohne Qualitätsverlust vergrössern lässt.

Wenn Sie die Grafiken z. B. in einem Ordner `grafiken` speichern, lassen sie sich in LaTeX so
einbinden:

```latex
\includegraphics[width=\textwidth]{grafiken/pendel_periodendauer.pdf}
```

### Schriften

Die Schriften sind auf die LaTeX-Vorlage `VA_Grundraster.tex` abgestimmt:

- **Text** (Achsenbeschriftungen, Legende, Titel): *STIX Two Text*, die Hauptschrift der Arbeit.
  Ist sie auf dem Computer nicht installiert, nimmt das Programm *STIXGeneral*. Diese Schrift
  ist bei matplotlib immer dabei, ist die Vorgängerversion von STIX Two und sieht fast gleich
  aus. Welche Schrift verwendet wird, steht im Code in der Variable `TEXTSCHRIFT`.
- **Formeln** (alles in `$...$`, z. B. θ₀, T₀, t): *Computer Modern*. Die Vorlage legt keine
  eigene Formelschrift fest, darum setzt LaTeX Formeln in dieser Standardschrift. In den
  Grafiken sehen Formeln deshalb genau so aus wie im Text der Arbeit.

Wenn Sie STIX Two Text auch in den Grafiken exakt haben möchten, installieren Sie die Schrift in
Windows (Rechtsklick auf die `.otf`-Datei → „Installieren“). Danach findet das Programm sie
von selbst. Unter Umständen muss dafür einmalig der Schriften-Zwischenspeicher von matplotlib
gelöscht werden (Ordner `.matplotlib` im Benutzerordner).

## Welche Werte kann ich ändern?

Ganz oben in `pendel_simulation.py` steht der Abschnitt **EINSTELLUNGEN**. Dort kann man ändern:

| Name | Bedeutung | Standardwert |
|---|---|---|
| `G` | Erdbeschleunigung g in m/s² | 9.81 |
| `MASSE_STANDARD` | Masse m in kg, wenn man beim Start nur Enter drückt | 0.024 |
| `LAENGE_STANDARD` | Pendellänge l in m, wenn man beim Start nur Enter drückt | 20 |
| `STARTWINKEL_ZEITVERLAUF` | Startwinkel für Grafik 1 (je eine kleine Grafik) | 5, 10, 30, 60, 90 |
| `ANZAHL_SCHWINGUNGEN` | gezeigte Zeitspanne in Grafik 1, in Vielfachen von T₀ | 5 |
| `WINKEL_MIN`, `WINKEL_MAX`, `WINKEL_SCHRITT` | Winkelbereich für Grafik 2 | 1° bis 90° in 1°-Schritten |
| `GUELTIGKEITSGRENZE` | bis zu diesem Winkel wird der Bereich hinterlegt | 10° |
| `TABELLEN_WINKEL` | Winkel für die Tabelle (Terminal und Grafik 3) | dieselben wie `STARTWINKEL_ZEITVERLAUF`; eigene Liste möglich, z. B. `[1, 5, 10, 30, 60, 90]` |
| `FARBE_SIMULATION`, `FARBE_NAEHERUNG`, `FARBE_HERVORHEBUNG` | Farben für Simulation, Näherung und Hervorhebungen (als Hex-Code, z. B. `"#E62222"`) | |
| `GRAFIK_BREITE_CM` | Breite beider Grafiken in cm | 20 |
| `HOEHE_PRO_ZEITGRAFIK_CM` | Höhe **jedes** Graphen in Grafik 1 (inkl. Legende und Beschriftung), in cm | 8 |
| `HOEHE_PRO_PERIODENGRAFIK_CM` | Höhe **jedes** der beiden Graphen in Grafik 2, in cm | 11 |
| `HOEHE_PRO_TABELLENZEILE_CM` | Höhe jeder Zeile in Grafik 3 (Tabelle), in cm; das Bild wächst mit der Anzahl Winkel | 0.9 |
| `ABSTAND_ZWISCHEN_GRAFIKEN_CM` | leerer Abstand zwischen zwei Rahmen, in cm | 2 |
| `RAHMEN_ANZEIGEN` | Rahmen um jeden Graphen zeichnen? | `True` |
| `RAHMEN_FARBE`, `RAHMEN_LINIENBREITE` | Farbe und Strichstärke (in Punkt) der Rahmen | `"black"`, 1.0 |
| `RAHMEN_INNENABSTAND_CM` | Platz zwischen Rahmen und Inhalt, in cm | 0.5 |
| `RAHMEN_AUSSENRAND_CM` | Platz zwischen Rahmen und Bildrand, in cm | 0.3 |
| `ANZEIGE_ZOOM` | Vergrösserung im Fenster (z. B. 2 für schärfere Screenshots) | 1 |
| `SCHRIFTGROESSE`, `LINIENBREITE` | Aussehen der Grafiken | 15, 2.5 |
| `DPI` | Auflösung beim Speichern als PNG (nicht für die Anzeige) | 900 |

Alle Winkel werden in **Grad** angegeben. Nach einer Änderung einfach speichern und erneut auf
Run klicken.

Die gewählten Werte für m und l stehen in der Überschrift jedes Graphen.

## Welche Rolle spielt die Masse?

Die Pendelgleichung kommt aus Newtons Gesetz „Masse mal Beschleunigung = Kraft“. Entlang der
Kreisbahn wirkt die Rückstellkraft F = −m·g·sin(θ), die Bahnbeschleunigung ist a = l·θ''.
Also gilt

    m · l · θ'' = −m · g · sin(θ)

Die Masse steht auf beiden Seiten genau einmal als Faktor. Man kann also durch m teilen, und
zwar **bei jedem Winkel**, auch bei grossen. Der Sinus ändert daran nichts. Es bleibt

    θ'' = −(g/l) · sin(θ)

Deshalb hängen der Verlauf θ(t) und die Periodendauer T **nicht von der Masse ab**, nur von l
und g. Ein schweres Pendel braucht zwar eine grössere Kraft, ist aber im gleichen Mass träger.
Das Programm rechnet absichtlich mit Kraft und Masse (Funktion `pendel_gleichung`), damit man das
nachprüfen kann: Bei 2 kg oder 50 kg kommen genau dieselben Zahlen heraus wie bei 1 kg.

Die Masse spielt erst eine Rolle bei Grössen wie der Seilkraft oder der Energie, oder beim echten
Pendel mit Luftwiderstand. Diese Effekte enthält das mathematische Pendel nicht.

## Was hängt von der Länge ab?

Ein längeres Pendel schwingt langsamer: T₀ = 2π·√(l/g) wächst mit der Wurzel der Länge
(bei l = 4 m ist T₀ doppelt so gross wie bei l = 1 m). Auch die echte Periodendauer T wird im
gleichen Verhältnis länger. Die **prozentuale Abweichung** von T₀ hängt daher nur vom
Startwinkel ab und ist für jede Länge gleich, z. B. immer etwa 18 % bei 90°.

## Warum ein System erster Ordnung?

Die Pendelgleichung enthält die **zweite** Ableitung θ''. Die üblichen numerischen Verfahren
(auch `solve_ivp`) können aber nur Gleichungen mit **ersten** Ableitungen lösen.

Der Trick: Man führt die Winkelgeschwindigkeit als zweite Unbekannte ein,
θ_dot = θ'. Dann wird aus *einer* Gleichung zweiter Ordnung ein *System aus zwei* Gleichungen
erster Ordnung:

    θ'      = θ_dot
    θ_dot'  = F / (m·l) = -(g/l) · sin(θ)

Die erste Zeile sagt nur, dass θ_dot die Ableitung von θ ist. Die zweite Zeile ist die
eigentliche Pendelgleichung. Der Zustand des Pendels zu jedem Zeitpunkt besteht damit aus zwei
Zahlen: dem Winkel θ und der Winkelgeschwindigkeit θ_dot. Für den Start braucht man genau diese
zwei Werte: θ(0) = θ₀ und θ_dot(0) = 0.

## Was macht `solve_ivp` ungefähr?

`solve_ivp` aus der Bibliothek scipy löst ein „Anfangswertproblem“ (englisch *initial value
problem*, daher der Name). Man gibt ihm

- die Gleichungen (wie sich θ und θ_dot gerade ändern),
- die Startwerte θ₀ und 0,
- und die Zeitspanne.

Das Programm geht dann in vielen kleinen Zeitschritten vorwärts. In jedem Schritt schaut es, wie
schnell sich θ und θ_dot gerade ändern, und berechnet daraus die Werte ein kleines Stück später.
Damit das genau wird, wertet das Verfahren die Gleichung pro Schritt an mehreren Zwischenpunkten
aus (Runge-Kutta-Verfahren, hier die sehr genaue Variante `DOP853`).

Die Schrittweite passt `solve_ivp` selbst an: Es schätzt in jedem Schritt seinen eigenen Fehler.
Ist der Fehler grösser als erlaubt, wird der Schritt mit kleinerer Schrittweite wiederholt.
Die erlaubten Fehler werden mit `rtol = 1e-11` und `atol = 1e-12` sehr klein vorgegeben.

Zusätzlich kann `solve_ivp` **Ereignisse** finden. Das Programm nutzt das, um die Zeitpunkte zu
bestimmen, an denen das Pendel durch die Ruhelage θ = 0 geht (immer in derselben Richtung).
Der Abstand zwischen zwei solchen Durchgängen ist genau eine Periodendauer T.

## Was sieht man in den Grafiken?

### Grafik 1: `pendel_zeitverlauf`

Ein Graph pro Startwinkel, untereinander. Jeweils gezeigt ist die Auslenkung θ über der Zeit,
so viele Schwingungen lang wie `ANZAHL_SCHWINGUNGEN` angibt. Über jedem Graphen stehen eine
Überschrift (Startwinkel, m und l) und die Legende, darunter die Zeitachse mit Beschriftung:

- **durchgezogen** (`FARBE_SIMULATION`): Simulation der exakten Gleichung,
- **gestrichelt** (`FARBE_NAEHERUNG`): Kleinwinkelnäherung θ₀ · cos(ω·t).

Bei **5°** liegen die beiden Kurven praktisch aufeinander. Je grösser der Startwinkel, desto
schneller laufen sie auseinander: Das echte Pendel schwingt **langsamer** als die Näherung
vorhersagt, seine Kurve hinkt immer mehr hinterher. Bei **90°** wächst der Rückstand pro
Schwingung um etwa 18 % einer Periode, nach drei Schwingungen sind die Kurven schon fast
gegenphasig. Die Amplitude bleibt dabei gleich, weil keine Reibung eingerechnet ist.

### Grafik 2: `pendel_periodendauer`

- **Oben:** Periodendauer T in Abhängigkeit vom Startwinkel θ₀. Die durchgezogene Kurve ist
  die Simulation, die gestrichelte waagrechte Linie ist T₀ aus der Kleinwinkelnäherung (für
  alle Winkel gleich). Überschrift und Legende stehen oberhalb des Graphen, damit sie keine
  Kurve verdecken.
- **Unten:** Um wie viel Prozent die echte Periodendauer länger ist als T₀,
  also (T − T₀)/T₀ · 100 %. Dieser Wert hängt weder von der Masse noch von der Länge ab.

Beide Graphen haben ihre eigene Beschriftung der Winkelachse.

Der Bereich bis 10°, in dem die Kleinwinkelnäherung gelten soll, ist in `FARBE_HERVORHEBUNG`
leicht hinterlegt. Dort ist
die Abweichung höchstens 0.19 %. Danach wächst sie immer schneller und erreicht bei 90° etwa 18 %.

### Grafik 3: `pendel_tabelle`

Die Kontrolltabelle (siehe unten) als Bild, im gleichen Stil und mit gleich breitem Rahmen wie
die anderen Grafiken. Spalten: Startwinkel, T aus der Simulation, T aus der exakten Formel,
Unterschied zwischen beiden in Prozent und um wie viel Prozent T länger ist als T₀. Die Zeilen
bis 10° (Kleinwinkelbereich) sind wie in Grafik 2 leicht hinterlegt. Welche Winkel in der
Tabelle stehen, legt `TABELLEN_WINKEL` fest. Standardmässig sind das dieselben Winkel wie in
Grafik 1 (`STARTWINKEL_ZEITVERLAUF`).

### Kontrolle

Am Ende vergleicht das Programm die simulierten Periodendauern mit der exakten Formel

    T = 4 · √(l/g) · K(m)      mit  m = sin²(θ₀/2)

(K = vollständiges elliptisches Integral erster Art, in scipy `ellipk`). Simulation und exakte
Formel stimmen auf etwa 10 Stellen überein.

Die folgende Tabelle gilt für l = 1 m (bei jeder Masse). Bei einer anderen Länge ändern sich
die Periodendauern, die Prozentwerte bleiben gleich.

| θ₀ | T in s | T länger als T₀ |
|---|---|---|
| 1° | 2.00610 | 0.0019 % |
| 5° | 2.00702 | 0.048 % |
| 10° | 2.00989 | 0.19 % |
| 30° | 2.04099 | 1.74 % |
| 60° | 2.15287 | 7.32 % |
| 90° | 2.36784 | 18.03 % |
