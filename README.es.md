# Structura

[English](README.md) · [Français](README.fr.md) · **Español**

<p align="center"><img src="docs/img/icon.png" width="128" alt="Structura"></p>

<p align="center"><img src="docs/img/editor.png" alt="Editor de Structura: paleta de moléculas, lienzo 2D, inspector de propiedades y ecuaciones mhchem"></p>

<p align="center"><img src="docs/img/3d.png" width="49%" alt="Vista 3D: modelo de bolas y varillas de la D-glucosa"> <img src="docs/img/lego.png" width="49%" alt="Modo Lego: piezas con puertos tipados"></p>

**Structura** es una aplicación de escritorio multiplataforma (macOS, Windows, Linux) para química, escrita íntegramente en Rust.

- **Moléculas como piezas de Lego.** Cada fragmento lleva *puertos* tipados (nucleófilo, electrófilo, genérico). Dos puertos compatibles encajan: una condensación libera una molécula pequeña (H₂O en un enlace glucosídico, peptídico, éster o fosfoéster). Así se construyen azúcares, aminoácidos y nucleótidos.
- **Vista 3D y edición segura.** Se calcula y minimiza un modelo 3D con todos los átomos, que se exporta a XYZ o PDB. Los editores rechazan las modificaciones que violarían la valencia (carbono pentavalente, hidrógeno divalente, oxígeno neutro trivalente...).
- **Efectos probabilistas.** Structura estima las interacciones intra e intermoleculares (puentes de hidrógeno, puentes salinos, Van der Waals, apilamiento π, efecto hidrofóbico) mediante probabilidades de Boltzmann, y clasifica las reacciones posibles según su probabilidad, a partir de energías de activación y constantes de Eyring/Arrhenius.
- **Reglas de reacción editables.** Las reglas se escriben en SMIRKS en un archivo de texto (`crates/structura-sim/rules/biochem.rules`), con nombres en inglés, francés y español.
- **Redes de reacciones.** Los modelos Antimony y SBML se cargan, se simulan con EDO (determinista) o SSA (Gillespie, estocástico) y se exportan.
- **Un catálogo de 611 moléculas** (aminoácidos, fármacos, azúcares, lípidos, nucleótidos, vitaminas...) procedente de PubChem, y **búsqueda en línea** en PubChem, ChEMBL y ChEBI.
- **Ecuaciones mhchem.** Las ecuaciones se escriben en sintaxis LaTeX `mhchem` (`\ce{...}`), se equilibran automáticamente y se muestran en LaTeX, Unicode o texto enriquecido.
- **Importación desde Marvin JS y otros editores.** Structura lee MRV (XML), MOL/SDF y SMILES, desde un archivo, arrastrando y soltando o desde el portapapeles. Ketcher, ChemDraw, JSME y PubChem funcionan igual.
- **El lenguaje Structura-Pipe.** Un lenguaje de scripts línea a línea para ensamblar moléculas, predecir reacciones y lanzar simulaciones, con un operador pipe: `x | f(args)` equivale a `f(x, args)`.
- **Tres idiomas.** La interfaz está disponible en inglés (por defecto), francés y español.

Consulte [docs/USER_GUIDE.md](docs/USER_GUIDE.md) para la guía de uso, [docs/LANGUAGE.md](docs/LANGUAGE.md) para la referencia del lenguaje y [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) para el diseño.

> **Estado.** El proyecto está en desarrollo.

## Por qué estos formatos

Structura usa estándares existentes en lugar de inventar un lenguaje de química:

| uso | estándar |
|---|---|
| mostrar e introducir ecuaciones | mhchem (`\ce{...}`) |
| almacenar y copiar estructuras | SMILES |
| escribir reglas de reacción | SMIRKS |
| intercambiar y simular redes cinéticas | Antimony / SBML |
| intercambiar estructuras con otros programas | MOL/SDF, MRV, XYZ, PDB |

Structura-Pipe solo enlaza estos estándares: llama a las funciones correspondientes y muestra los resultados.

## Arquitectura

El proyecto es un espacio de trabajo de Cargo. El núcleo no depende de la interfaz, y la misma lógica sirve a la GUI y a la línea de comandos.

| crate | función | depende de |
|---|---|---|
| `structura-core` | grafo molecular, tabla periódica, piezas Lego (`Brick`, `Port`, `Assembly::snap`), percepción de ciclos, formatos (SMILES, MOL/SDF, MRV), coordenadas 2D, modelo 3D (`geom3d`, exportación XYZ/PDB), control de valencia, SMARTS/SMIRKS, biblioteca de piezas, catálogo de 611 moléculas, idiomas (`Lang`) | — |
| `structura-sim` | descriptores, grupos funcionales, interacciones no covalentes, reglas de reacción (`RuleSet`, `rules/biochem.rules`), cinética de Eyring/Arrhenius, simulación de Gillespie | core |
| `structura-lang` | ecuaciones mhchem (análisis, equilibrado, representación), lenguaje Structura-Pipe, redes de reacciones Antimony/SBML (EDO y SSA) | core, sim |
| `structura-net` | búsqueda y recuperación en línea: PubChem, ChEMBL, ChEBI (nombre, fórmula, similitud, subestructura) | core |
| `structura-app` | interfaz gráfica egui/eframe, binario `structura` | todos |
| `structura-cli` | interfaz de línea de comandos, binario `structura-cli` | todos |

## Compilación

Se necesita una toolchain de Rust reciente, instalada con [rustup](https://rustup.rs). La CI compila y prueba el proyecto en macOS, Windows y Linux.

### macOS

No se necesita ninguna dependencia adicional del sistema. Instale las herramientas de línea de comandos de Xcode si aún no lo ha hecho:

```sh
xcode-select --install
```

### Windows

Instale las herramientas de compilación de Visual Studio (carga de trabajo «Desarrollo de escritorio con C++»), requeridas por el destino predeterminado `x86_64-pc-windows-msvc` de rustup.

### Linux (Debian, Ubuntu)

Instale las bibliotecas que requieren eframe (ventanas) y rfd (diálogos de archivos):

```sh
sudo apt-get update
sudo apt-get install -y \
  libxkbcommon-dev libgtk-3-dev libxcb-render0-dev \
  libxcb-shape0-dev libxcb-xfixes0-dev libssl-dev \
  libwayland-dev libxkbcommon-x11-dev pkg-config
```

### Ejecutar la interfaz gráfica

```sh
cargo run --release
```

El workspace solo tiene un binario por defecto (`structura-app`), así que el comando anterior lanza la GUI. El binario generado es `target/release/structura`.

### Ejecutar la línea de comandos

```sh
cargo run --release -p structura-cli -- run examples/glycolysis.sp
```

Subcomandos: `run <archivo.sp>`, `info`, `convert`, `balance`, `predict`. Ejecute `cargo run --release -p structura-cli -- help` para la ayuda completa.

### Paquete macOS (.app)

```sh
scripts/bundle-macos.sh
```

El script compila la GUI y crea `target/release/bundle/Structura.app`, con un `Info.plist` (macOS 11 como mínimo) y una firma ad hoc.

### Pruebas

```sh
cargo build --release
cargo test --workspace
```

## Uso rápido

1. Lance la interfaz gráfica (comando anterior).
2. Abra `examples/ethanol.mrv` arrastrando y soltando: el etanol aparece en 2D.
3. Abra la pestaña **Propiedades** del inspector para ver la fórmula y la masa molar, y cambie al modo **3D** para ver el modelo.
4. En el editor de ecuaciones, escriba `C2H5OH + O2 -> CO2 + H2O` y haga clic en **Equilibrar**: `C2H5OH + 3 O2 -> 2 CO2 + 3 H2O`.
5. En la consola, ejecute `examples/lego_peptide.sp` para ensamblar el tripéptido Gly-Ala-Ser mediante enlaces peptídicos.
6. En la pestaña **Red**, cargue `examples/glycolysis.ant` para simular la fase preparatoria de la glucólisis.

Ejemplos del repositorio:

| archivo | contenido |
|---|---|
| `examples/glycolysis.sp` | fase preparatoria de la glucólisis (pasos 1 a 4) |
| `examples/glycolysis.ant` | modelo Antimony de la glucólisis (cinética de Michaelis-Menten) |
| `examples/network.sp` | carga, simulación EDO y SSA, exportación SBML |
| `examples/lego_peptide.sp` | tripéptido Gly-Ala-Ser |
| `examples/disaccharides.sp` | maltosa, lactosa, sacarosa |
| `examples/balancing.sp` | ecuaciones mhchem y equilibrado, incluida redox |
| `examples/interactions.sp` | interacciones glucosa–agua y puente salino según el pH |
| `examples/glucose.mol`, `examples/ethanol.mrv`, `examples/glycolysis.smi` | archivos de importación |

## Búsqueda en línea y privacidad

La pestaña **En línea** de la paleta consulta PubChem, ChEMBL y ChEBI. Solo se envía a estos servicios públicos el texto introducido (nombre, fórmula, SMILES para similitud o subestructura), además del CID de la molécula elegida para recuperarla. No se transmite ningún otro dato del usuario ni del documento. Las peticiones llevan el nombre «Structura/0.1» en su cabecera y PubChem está limitado a 5 peticiones por segundo.

Las estructuras del catálogo proceden de **PubChem (NCBI)**. Los datos de PubChem son de dominio público; aun así, debe citarse su fuente: «Structures from PubChem (https://pubchem.ncbi.nlm.nih.gov)». ChEMBL y ChEBI tienen sus propias condiciones de uso, consultables en sus sitios web.

## Integración continua

- `.github/workflows/ci.yml`: pruebas (`cargo test --workspace`) y compilación release en Ubuntu, macOS y Windows, en cada push y pull request;
- `.github/workflows/release.yml`: con cada etiqueta `v*`, compila el binario `structura` para Linux x86_64, Windows x86_64, macOS Apple Silicon y macOS Intel, y publica los archivos en la release de GitHub.

## Licencia

Structura se distribuye bajo licencia **MIT** o **Apache-2.0**, a su elección. Véanse [LICENSE-MIT](LICENSE-MIT) y [LICENSE-APACHE](LICENSE-APACHE).

## Créditos

La arquitectura de Structura (un núcleo sin interfaz, un crate de lenguaje con pipe, una CLI y una GUI encima) se inspira en [Sculta](https://github.com/wrong-nebula/sculta), un núcleo CAD escrito en Rust. No se reutiliza código de Sculta: todo está escrito desde cero.
