import json

import pytest

from qpcr_storage import (
    load_working_draft,
    new_run,
    save_run,
    save_working_draft,
    storage_paths,
)


def workspace(monkeypatch, tmp_path):
    root = tmp_path.resolve() / 'EasyLab Next'
    (root / 'data').mkdir(parents=True)
    (root / 'workspace.json').write_text(json.dumps({'id':'demo', 'format':'easylab.workspace', 'version':1}))
    (root / '.writer.json').write_text(json.dumps({'token':'writer'}))
    for key in ['DATA_PATH','SETTINGS_PATH','EXPORTS_PATH']:
        monkeypatch.delenv('EASYLAB_' + key, raising=False)
    monkeypatch.setenv('EASYLAB_RUNTIME_ROOT', str(root))
    monkeypatch.setenv('EASYLAB_WORKSPACE_ID', 'demo')
    monkeypatch.setenv('EASYLAB_WRITER_ID', 'writer')
    return root


def test_disconnected_workspace_is_never_recreated_or_overwritten(monkeypatch, tmp_path):
    root = workspace(monkeypatch, tmp_path)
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


def test_folder_workspace_draft_round_trips_run_and_exact_unpreviewed_paste(monkeypatch, tmp_path):
    root = workspace(monkeypatch, tmp_path)
    run = new_run()
    run['name'] = 'HCAR2 pilot'
    run['revision'] = 3
    paste = 'Well\tGene\tLabel\tCq\nA1\tHCAR2\t007\t22.40\nA2\tHCAR2\t\tUndetermined'

    target = save_working_draft(run, paste)
    recovered = load_working_draft()

    assert target == root / 'data' / 'qPCR Analysis' / 'data' / 'working-draft.json'
    assert recovered['run'] == run
    assert recovered['pasteText'] == paste


def test_working_draft_is_separate_from_saved_revisions_and_rejects_links(monkeypatch, tmp_path):
    root = workspace(monkeypatch, tmp_path)
    run = new_run()
    saved = save_run(run)
    previous = saved.read_bytes()
    save_working_draft(run, 'A\tB\n1\t2')
    run['name'] = 'Changed only in draft'
    save_working_draft(run, 'A\tB\n1\t3')
    assert saved.read_bytes() == previous
    assert load_working_draft()['run']['name'] == 'Changed only in draft'

    outside = tmp_path / 'outside.json'
    outside.write_text('leave me alone')
    draft_path = root / 'data' / 'qPCR Analysis' / 'data' / 'working-draft.json'
    draft_path.unlink()
    draft_path.symlink_to(outside)
    with pytest.raises(ValueError, match='Linked'):
        save_working_draft(run, 'replacement')
    assert outside.read_text() == 'leave me alone'
