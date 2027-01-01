set -e
cd "$(dirname "$0")"; rm -rf src fonts tmp; python3 build.py
run() { d=tmp/$1; mkdir -p $d; cp -r src $d/; shift; (cd $d && fontmake -m src/font.designspace "$@" --output-dir out --verbose ERROR); }
run var -o variable & a=$!
run otf -i -o otf & b=$!
run ttf -i -o ttf & c=$!
wait $a; wait $b; wait $c
mkdir -p fonts/variable fonts/web
mv tmp/var/out/*.ttf "fonts/variable/QuoinSans[TURN,wght].ttf"; mv tmp/otf/out fonts/otf; mv tmp/ttf/out fonts/ttf; rm -r tmp
python3 - <<'P'
import glob,os
from fontTools.ttLib import TTFont
for p in glob.glob('fonts/ttf/*.ttf')+glob.glob('fonts/variable/*.ttf'):
    f=TTFont(p); f.flavor='woff2'; f.save('fonts/web/'+os.path.basename(p)[:-4].replace('[TURN,wght]','-Variable')+'.woff2')
P
