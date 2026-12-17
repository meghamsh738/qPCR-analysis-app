import json

import pytest

from qpcr_storage import new_run, save_run, storage_paths


def test_disconnected_workspace_is_never_recreated_or_overwritten(monkeypatch, tmp_path):
    root = tmp_path.resolve() / 'EasyLab Next'
    (root / 'data').mkdir(parents=True)
    (root / 'workspace.json').write_text(json.dumps({'id':'demo', 'format':'easylab.workspace', 'version':1}))
    (root / '.writer.json').write_text(json.dumps({'token':'writer'}))
    for key in ['DATA_PATH','SETTINGS_PATH','EXPORTS_PATH']:
        monkeypatch.delenv('EASYLAB_' + key, raising=False)
    monkeypatch.setenv('EASYLAB_RUNTIME_ROOT', str(root))
    monkeypatch.setenv('EASYLAB_WORKSPACE_ID', 'demo')
    monkeypatch.setenv('EASYLAB_WRITER_ID', 'writer')
    run = new_run()
    saved = save_run(run)
    assert root in saved.parents
    previous = saved.read_bytes()
    offline = root.rename(root.parent / 'offline')
    with pytest.raises(ValueError, match='unavailable'):
        save_run(new_run())
    assert not root.exists()
    offline.rename(root)
    assert save_run(run) == saved
    (root / '.writer.json').write_text(json.dumps({'token':'changed'}))
    with pytest.raises(ValueError, match='unavailable'):
        storage_paths()
    assert saved.read_bytes() == previous
