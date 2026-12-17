import io
import json
from pathlib import Path
import pandas as pd
import pytest
from openpyxl import load_workbook
from qpcr_io import read_table, suggested_mapping, map_columns, excel_results
from qpcr_storage import new_run, encode_package, decode_package, save_run, save_preset, load_presets, save_working_draft, load_working_draft, storage_paths
from qpcr_session import changed, fresh_run
from qpcr_graphs import result_figure, static_figure, highlight_selected_sample

@pytest.fixture(autouse=True)
def isolated(tmp_path,monkeypatch):
    monkeypatch.setenv('EASYLAB_RUNTIME_ROOT',str(tmp_path/'next'))
    for key in ['EASYLAB_DATA_PATH','EASYLAB_SETTINGS_PATH','EASYLAB_EXPORTS_PATH']:
        monkeypatch.delenv(key,raising=False)

def test_native_results_preserves_undetermined_and_invalid():
    raw,details=read_table(b'Instrument metadata\nWell\tTarget Name\tSample Name\tCt\nA1\tIL1b\tAnimal 1\tUndetermined\nA2\tIL1b\tAnimal 1\tbad\n','results.txt')
    mapping=suggested_mapping(raw)
    assert mapping['Gene']=='Target Name' and mapping['Label']=='Sample Name'
    mapped=map_columns(raw,mapping)
    assert list(mapped.Cq)==['Undetermined','bad'] and len(mapped)==2


def test_paste_grid_marks_invalid_cells_without_normalising_identifiers():
    from paste_grid.validation import paste_grid_issues
    source = 'Well\tGene\tLabel\tCq\nA1\tTarget\t007\t22.40\nA2\tTarget\t\tbad'
    issues = paste_grid_issues(source)
    assert issues == [
        {'row': 2, 'col': 2, 'message': 'Label is missing.'},
        {'row': 2, 'col': 3, 'message': 'Cq must be numeric or Undetermined.'},
    ]
    raw, _ = read_table(source.encode(), 'pasted.tsv')
    assert raw.loc[0, 'Label'] == '007'
    assert raw.loc[0, 'Cq'] == '22.40'


def test_draft_receipts_hash_exact_utf8_text_and_keep_errors_separate():
    from paste_grid import draft_commit_receipt, draft_error_receipt, draft_offer_receipt
    source = 'Well\tLabel\nA1\t 007 α \n'
    receipt = draft_commit_receipt(source, 'run<1>', 4)
    assert 'data-easylab-draft ' in receipt
    assert 'data-easylab-draft-protocol="1"' in receipt
    assert 'data-easylab-draft-sha256="f132557f63740a42d0a5c9a856f18cc1213f2d0280126b2c62b7cc840cd0baaa"' in receipt
    assert 'data-easylab-draft-run-id="run&lt;1&gt;"' in receipt
    error = draft_error_receipt('save<failed>')
    assert 'data-easylab-draft-error ' in error
    assert 'data-easylab-draft ' not in error
    assert 'save&lt;failed&gt;' in error
    offer = draft_offer_receipt('')
    assert 'data-easylab-draft-offer ' in offer
    assert 'data-easylab-draft-offer-sha256="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"' in offer


def test_pasted_tsv_stays_tabular_when_last_header_is_cq_and_label_contains_commas():
    source = 'Well\tGene\tLabel\tCq\nA1\tTarget\tMouse 7, cortex, repeat\t22.40'
    raw, details = read_table(source.encode(), 'Pasted plate.tsv')
    assert list(raw.columns) == ['Well', 'Gene', 'Label', 'Cq']
    assert raw.loc[0, 'Label'] == 'Mouse 7, cortex, repeat'
    assert raw.loc[0, 'Cq'] == '22.40'
    assert details == 'header row 1'

def test_duplicate_headers_blocked():
    with pytest.raises(ValueError,match='Duplicate'):
        read_table(b'Well,Gene,Label,Cq,Cq\nA1,T,S,1,2','bad.csv')

def test_package_restores_decisions_and_graphs_and_detects_edits():
    run=new_run();run.update(graph={'scale':'Log','title':'Expression'},wells=[{'Keep':False,'Reason':'Incorrect identity','OriginalCq':'Undetermined'}])
    decoded=decode_package(encode_package(run))
    assert decoded==run
    corrupted=json.loads(encode_package(run));corrupted['run']['name']='changed'
    with pytest.raises(ValueError,match='checksum'):
        decode_package(json.dumps(corrupted).encode())
    first=save_run(run);run['revision']+=1;run['name']='Changed';second=save_run(run)
    assert first!=second and first.exists()


def test_standalone_module_does_not_create_workspace_drafts(tmp_path):
    assert save_working_draft(new_run(), 'unpreviewed') is None
    assert load_working_draft() is None
    assert not list(tmp_path.rglob('working-draft.json'))

def test_storage_rejects_external_and_symlink_paths(tmp_path,monkeypatch):
    monkeypatch.setenv('EASYLAB_DATA_PATH',str(tmp_path/'stable'))
    with pytest.raises(ValueError,match='separate'):
        storage_paths()
    monkeypatch.delenv('EASYLAB_DATA_PATH')
    alias=tmp_path/'alias';alias.symlink_to(tmp_path/'next',target_is_directory=True)
    monkeypatch.setenv('EASYLAB_RUNTIME_ROOT',str(alias))
    with pytest.raises(ValueError,match='symbolic'):
        storage_paths()

def test_new_run_and_presets_do_not_approve_experimental_decisions():
    run=new_run();run['settings'].update(references=['R'],calibrators=['S'],efficiency_confirmed=True);run['approvals']={'3':4};run['results']={'x':[1]}
    save_preset('Lab',run['settings'],{'scale':'Log'})
    assert 'references' not in load_presets()['Lab']['settings']
    fresh=fresh_run(run)
    assert not fresh['approvals'] and not fresh['settings']['references'] and not fresh['settings']['efficiency_confirmed']
    result=changed(run,{'wells':[{'Cq':15}]},2)
    assert not result['results'] and '3' not in result['approvals']
    result=changed(result,{'results':{'samples':[1]}},4)
    assert result['results']['samples']==[1]

def test_excel_treats_imported_formula_as_text():
    book=load_workbook(io.BytesIO(excel_results({'Samples':pd.DataFrame({'Label':['=1+1']})},{})))
    assert book['Samples']['A2'].value=='=1+1' and book['Samples']['A2'].data_type=='s'

def test_plot_and_exports_use_same_eligible_sample_values():
    frame=pd.DataFrame({'SampleId':['a','b','c','d'],'Label':['A','B','C','D'],'Group':['C','C','T','T'],'Value':[0.,1.,2.,9.],'Eligible':[True,True,True,False],'Status':['ok']*4})
    fig,points,omitted=result_figure(frame,{'scale':'Log','palette':{'C':'#123456'}})
    assert len(points)==2 and omitted==1 and list(points.Value)==[1.,2.]
    assert fig.layout.yaxis.type=='log'
    point_trace=next(trace for trace in fig.data if trace.mode=='markers' and trace.customdata is not None)
    assert point_trace.marker.color=='#123456'
    assert len(static_figure(frame,{'scale':'Linear'},'png'))>1000
    assert len(static_figure(frame,{'scale':'Linear'},'svg'))>1000
    assert len(static_figure(frame,{'scale':'Linear'},'pdf'))>1000

def test_graph_review_keeps_points_coloured_by_group_and_uses_compact_mean_marks():
    frame=pd.DataFrame({
        'SampleId':['c1','c2','t1','t2'], 'Label':['C1','C2','T1','T2'],
        'Group':['Control','Control','Study','Study'], 'Value':[.8,1.0,1.2,1.6],
        'Eligible':[True]*4, 'Status':['Ready']*4,
    })
    fig,points,omitted=result_figure(frame,{'scale':'Linear','palette':{'Control':'#2563eb','Study':'#e76f51'}})
    assert fig.layout.height==420
    assert tuple(fig.layout.xaxis.range)==(-.5,1.5)
    assert fig.layout.xaxis.showgrid is False
    assert len(points)==4 and omitted==0
    means=[trace for trace in fig.data if trace.mode=='lines']
    assert len(means)==2
    assert all(abs(trace.x[1]-trace.x[0])==pytest.approx(.15) for trace in means)
    assert all(trace.line.color=='#667085' for trace in means)

    highlight_selected_sample(fig,'t1',8)
    control_mean,control,study_mean,study,outline=fig.data
    assert list(control.selectedpoints)==[]
    assert list(study.selectedpoints)==[0]
    assert control.marker.color=='#2563eb'
    assert study.marker.color=='#e76f51'
    assert study.selected.marker.color is None
    assert study.selected.marker.size==10
    assert outline.mode=='markers'
    assert outline.x[0]==pytest.approx(study.x[0]) and outline.y[0]==pytest.approx(study.y[0])
    assert outline.marker.line.color=='#172033'
    assert outline.customdata is None and outline.hoverinfo=='skip' and outline.showlegend is False

def test_launcher_refuses_existing_port(tmp_path,monkeypatch):
    import os
    import socket
    import subprocess
    import sys
    probe=socket.socket()
    try:
        probe.bind(('127.0.0.1',18501))
    except OSError:
        probe.close()
        pytest.skip('Port already used by another task; leave it untouched')
    try:
        probe.listen()
        root=Path(__file__).resolve().parents[1]
        result=subprocess.run([sys.executable,str(root/'run_next.py')],cwd=root,capture_output=True,text=True,timeout=15,env=os.environ.copy())
        assert result.returncode != 0
        assert 'already in use' in result.stderr
    finally:
        probe.close()

def test_oversized_package_is_never_saved(tmp_path,monkeypatch):
    import qpcr_storage
    monkeypatch.setattr(qpcr_storage,'MAX_PACKAGE_BYTES',1024)
    run=new_run();run['sources']=[{'base64':'x'*2048}]
    with pytest.raises(ValueError,match='package limit'):
        encode_package(run)
    with pytest.raises(ValueError,match='package limit'):
        save_run(run)
    assert not list(tmp_path.rglob('*.easylab.json'))

def test_png_dimensions_match_settings():
    from PIL import Image
    frame=pd.DataFrame({'SampleId':['a','b'],'Label':['A','B'],'Group':['C','C'],'Value':[1.,2.],'Eligible':[True,True],'Status':['Ready','Ready']})
    data=static_figure(frame,{'width':1000,'height':600,'scale':'Linear'},'png')
    assert Image.open(io.BytesIO(data)).size == (1000,600)

def test_graph_auto_labels_follow_endpoint_but_custom_labels_are_preserved():
    from qpcr_session import graph_defaults
    original=graph_defaults({},'Standard curve','T','Target/reference ratio',['C','T'])
    changed_plot=graph_defaults(original,'Standard curve','T','Calibrator-relative fold change',['C','T'])
    assert changed_plot['ylabel']=='Calibrator-relative fold change'
    custom=dict(original,ylabel='Target expression',title='Treatment effect')
    changed_plot=graph_defaults(custom,'ΔΔCq','Other','Calibrator-relative fold change',['C','T'])
    assert changed_plot['ylabel']=='Target expression' and changed_plot['title']=='Treatment effect'

def test_revisiting_sample_map_preserves_assay_specific_standard_decisions():
    from qpcr_session import preserve_standard_decisions
    old=[{'Plate':'P','Gene':'G','Label':'S2','Concentration':123.,'Include':False,'Reason':'Preparation error'}]
    generated=[{'Plate':'P','Gene':'G','Label':'S1','Concentration':16.,'Include':True,'Reason':''},{'Plate':'P','Gene':'G','Label':'S2','Concentration':4.,'Include':True,'Reason':''}]
    merged=preserve_standard_decisions(generated,old)
    assert merged[1]==old[0]
    assert merged[0]==generated[0]
    series_change=preserve_standard_decisions(generated,old,preserve_concentrations=False)
    assert series_change[1]['Concentration']==4. and series_change[1]['Include'] is False

def test_nested_storage_links_cannot_redirect_experiment_writes(tmp_path):
    paths=storage_paths()
    stable=tmp_path/'existing-data';stable.mkdir()
    (paths['data']/'experiments').symlink_to(stable,target_is_directory=True)
    with pytest.raises(ValueError,match='Linked'):
        save_run(new_run())
    assert not list(stable.iterdir())
