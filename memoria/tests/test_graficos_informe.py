import hashlib
import json

from memoria.src import graficos_informe as g
from memoria.src import visores


def test_catalogo_figuras():
    inventory = json.loads(g.MANIFEST.read_text(encoding='utf8'))['figuras']
    assert [v['numero'] for v in inventory] == list(range(1, 74))
    limited = {v['numero'] for v in inventory if v['origen'] == 'local'}
    assert limited == {1, 2, 3, 12, 14, 17, 24, 26, 29, 51}
    for item in inventory:
        if item['origen'] == 'lamina':
            f = g.DATA / 'graficos/laminas' / f"Figura_{item['numero']:02d}.png"
            assert hashlib.sha256(f.read_bytes()).hexdigest() == item['sha256_png']


def test_exporta_figuras_vigentes(tmp_path):
    report = g.generar(tmp_path)
    assert len(report['figuras_exportadas']) == 63
    assert {7, 15, 25, 30, 31, 53, 56, 73}.issubset(report['figuras_exportadas'])
    assert all((tmp_path / f'Figura_{i:02d}.png').is_file() for i in report['figuras_exportadas'])


def test_visores_vigentes():
    explorer = visores.explorador()
    assert len(explorer.layout.updatemenus[0].buttons) == 18
    assert any('3 quiebres' in v.name for v in explorer.data)
    assert sum(v.name == 'KP potencial' for v in explorer.data) == 3
    visor_b = visores.posiciones_b()
    assert len(visor_b.layout.updatemenus[0].buttons) == 8
    assert sum(v.name == 'Punto B' for v in visor_b.data) == 8
