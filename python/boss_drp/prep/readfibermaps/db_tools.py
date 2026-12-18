from boss_drp.utils.splog import splog
from boss_drp import MOUNTAIN, database_profile
from boss_drp.database import orm, crossmatch
from boss_drp.utils.targetflags_meta import get_TargetingFlags_meta

from sdss_access.path import Path
from sdss_access import Access

from astropy.table import Table, join, Column, unique

import warnings 
import os.path as ptt
import duckdb
import os
import numpy as np
import time
import logging



if not MOUNTAIN:
    try:
        import sdssdb
        splog.add_external_handlers(sdssdb.log.name)
        from boss_drp.database import orm
        SDSSDBVersion = os.getenv('SDSSDB_VER',None)
        if SDSSDBVersion is None:
            SDSSDBVersion=sdssdb.__version__
        no_db_poss = False
    except:
        sdssdb = None
        orm = None
        splog.info('WARNING: No SDSSDB access - Defaulting to no_db')
        no_db_poss = True
    else:
        no_db_poss = False
    from sdss_semaphore.targeting import TargetingFlags, SDSS6_TargetingFlags
    try:
        from  sdss_semaphore.targeting import logger as sem_log
        splog.add_external_handlers(sem_log.name)
    except:
        pass

else:
    no_db_poss=True


# if not no_db_poss:
#     from sdssdb.peewee.sdss5db.catalogdb import CatalogToGUVCat, GUVCat
#     from sdssdb.peewee.sdss5db.catalogdb import CatalogToAllWise, AllWise
#     from sdssdb.peewee.sdss5db.catalogdb import CatalogToTIC_v8
#     from sdssdb.peewee.sdss5db.catalogdb import TIC_v8, Gaia_DR2
#     from sdssdb.peewee.sdss5db.catalogdb import Gaia_DR3
#     from sdssdb.peewee.sdss5db.catalogdb import CatalogToGaia_DR3 as CatToGaia_DR3
#     from sdssdb.peewee.sdss5db.catalogdb import CatalogToTwoMassPSC as C2TM, TwoMassPSC
#     from sdssdb.peewee.sdss5db.catalogdb import SDSS_ID_flat
#     from sdssdb.peewee.sdss5db.catalogdb import SDSS_ID_stacked


#     from sdssdb.peewee.sdss5db.targetdb import Design, Field, Version
#     from sdssdb.peewee.sdss5db.targetdb import DesignToField as d2f
#     from sdssdb.peewee.sdss5db.targetdb import RevisedMagnitude
#     from sdssdb.peewee.sdss5db.targetdb import CartonToTarget, Carton, Version, Mapper, Target

def get_Catalog(catalog, no_remote=False, release='sdsswork', **kwrds):
    kwrds['ftype'] = 'parquet'
    kwrds['num'] = '*' #left here because it will not break anything, but was required at one point
    kwrds['v_targ'] = kwrds.pop('V_TARG','*')
    path   = Path(release=release, preserve_envvars=True)
    access = Access(release=release)

    cats = []
    if 'v_targ' in kwrds:
        if kwrds['v_targ'] == '*':
            max_version = '*'
            try:
                versions = [path.extract(catalog, x)['v_targ'] for x in path.expand(catalog, **kwrds)]
                max_version = max(versions, key=lambda v: tuple(map(int, v.split("."))))
            except:
                max_version = path.extract(catalog, path.expand(catalog, **kwrds)[-1])['v_targ']
            kwrds['v_targ'] = max_version
        
    for pt in path.expand(catalog, **kwrds):
        tkwrds = path.extract(catalog, pt)
        try:
            path.exists(catalog, **tkwrds)
        except:
            print(catalog, tkwrds)
            if 'num' not in tkwrds: tkwrds['num'] = '*'   #left here because it will not break anything, but was required at one point    
        if path.exists(catalog, **tkwrds):
            cats.append(path.full(catalog, **tkwrds))
        elif (not no_remote):
            if (path.exists(catalog, **tkwrds, remote=True)):
                tcat = path.full(catalog, **tkwrds)
                access.remote()
                access.add(catalog, **tkwrds)
                access.set_stream()
                valid = access.commit()
                if valid:
                    cats.append(tcat)
                else:
                    splog.info('ERROR: Cannot find/get'+ptt.basename(tcat))
                    exit()
            else:
                tcat = path.full(catalog, **tkwrds)
                splog.info('ERROR: Cannot find/get'+ptt.basename(tcat))
                exit()
        else:
            tcat = path.full(catalog, **tkwrds)
            splog.info('ERROR: Cannot find/get'+ptt.basename(tcat))
            exit()
    return(cats)


def pre_v1(search_table, catalogids, results, gaia_cols, db = True, fps=False,  
           release='sdsswork', no_remote=False,V_TARG='*'):
    # Get Gaia and Twomass for pre-v1 targets
    if db:
        CatalogToTIC_v8 = orm.catalogdb.CatalogToTIC_v8
        Gaia_DR2 = orm.catalogdb.Gaia_DR2
        TIC_v8 = orm.catalogdb.TIC_v8
        tp = CatalogToTIC_v8.select(CatalogToTIC_v8.catalogid, CatalogToTIC_v8.best, \
                                    Gaia_DR2.parallax,Gaia_DR2.pmra,Gaia_DR2.pmdec,Gaia_DR2.source_id.alias('gaia_id'),\
                                    TIC_v8.jmag.alias('j2mass'), TIC_v8.hmag.alias('h2mass'), TIC_v8.kmag.alias('k2mass'))\
                        .join(TIC_v8).join(Gaia_DR2, on=(TIC_v8.gaia == Gaia_DR2.source_id)).switch(CatalogToTIC_v8)\
                        .where(CatalogToTIC_v8.catalogid.in_(catalogids)).dicts()

    else:
        splog.warning('Getting TIC_v8 mags from SDSS MOS Targeting Product')
        catalog_to_tic_path = get_Catalog('mos_target_catalog_to_tic_v8', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tic_path = get_Catalog('mos_target_tic_v8', release=release, V_TARG=V_TARG, no_remote=no_remote)
        gaia_path = get_Catalog('mos_target_gaia_dr2_source', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tp = duckdb.execute("""
                SELECT
                    c.catalogid, c.best, g.parallax, g.pmra, g.pmdec, g.source_id AS gaia_id,
                    t.jmag AS j2mass, t.hmag AS h2mass, t.kmag AS k2mass
                FROM read_parquet(?) c
                JOIN read_parquet(?) t
                    ON c.target_id = t.id
                JOIN read_parquet(?) g
                    ON t.gaia = g.source_id
                WHERE c.catalogid IN ?
            """, [catalog_to_tic_path, tic_path, gaia_path, catalogids]).fetchdf().to_dict('records')
        
    for t in tp:
        if t['best'] is False: continue
        for key in t.keys():
            if t[key] is None:
                if key in ['parallax','pmra','pmdec','j2mass','h2mass','k2mass']:
                    t[key] = np.nan
                elif key in ['gaia_id']:
                    t[key] = -999
        try:
            t['catalogid']
        except:
            t['catalogid'] = t['catalog']
        if t['catalogid'] in results['icatalogid'].data:
            # Check if the is a matching row and update missing values
            row = results[results['icatalogid'] == t['catalogid']]
            if np.isnan(row['j2mass'][0]) and np.isnan(row['h2mass'][0]) and np.isnan(row['k2mass'][0]):
                for key in ['j2mass','h2mass','k2mass']:
                    results[results['icatalogid'] == t['catalogid']][key] = t[key]
            if row['gaia_id'][0] == -999:
                for key in gaia_cols:
                    results[results['icatalogid'] == t['catalogid']][key] = t[key]
            continue
        # catalogid is not in results yet
        if fps is True:
            results.add_row((t['catalogid'],int(t['gaia_id']),
                            float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))
        else:
            results.add_row((t['catalogid'],float(t['parallax']),float(t['pmra']),float(t['pmdec']),int(t['gaia_id']),
                            float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))
    
    return results


def _get_GUV(search_table, catalogids, db = True, release='sdsswork', no_remote=False,V_TARG='*'):
    # Get GUV Magnitudes
    GUV=False
    if db:
        CatalogToGUVCat = orm.catalogdb.CatalogToGUVCat
        GUVCat = orm.catalogdb.GUVCat
        tp = CatalogToGUVCat.select(CatalogToGUVCat.catalogid, CatalogToGUVCat.best, GUVCat.fuv_mag, GUVCat.nuv_mag)\
                        .join(GUVCat).switch(CatalogToGUVCat)\
                        .where(CatalogToGUVCat.catalogid.in_(catalogids)).dicts()
    else:
        splog.warning('Getting Allwise mags from SDSS MOS Targeting Product')

        catalog_to_guv_path = get_Catalog('mos_target_catalog_to_guvcat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        guv_path = get_Catalog('mos_target_guvcat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tp = duckdb.execute("""
                SELECT c.catalogid, c.best, g.fuv_mag, g.nuv_mag
                FROM read_parquet(?) c
                JOIN read_parquet(?) g
                    ON c.target_id = g.objid
                WHERE c.catalogid IN ?
            """, [catalog_to_guv_path, guv_path, catalogids]).fetchdf().to_dict('records')
    results = Table(names = ('icatalogid','fuv','nuv'), dtype=(int,float,float))
    for t in tp:
        if t['best'] is False: continue
        for key in t.keys():
            if t[key] is None:
                if key in ['fuv_mag','nuv_mag']:
                    t[key] = np.nan
        try:
            t['catalogid']
        except:
            t['catalogid'] = t['catalog']
        results.add_row((t['catalogid'],float(t['fuv_mag']),float(t['nuv_mag'])))
    if len(results) > 0:
        GUV = True
        search_table = join(search_table,results,keys='icatalogid', join_type='left')
    return GUV, search_table

def _get_allwise(search_table, catalogids, db=True, release='sdsswork', no_remote=False, V_TARG='*'):
    # Get allwise magnitudes
    allwise=False
    if db:
        CatalogToAllWise = orm.catalogdb.CatalogToAllWise
        AllWise = orm.catalogdb.AllWise
        tp = CatalogToAllWise.select(CatalogToAllWise.catalogid, CatalogToAllWise.best, AllWise.w1mpro, AllWise.w2mpro,
                                        AllWise.w3mpro, AllWise.w4mpro)\
                        .join(AllWise).switch(CatalogToAllWise)\
                        .where(CatalogToAllWise.catalogid.in_(catalogids)).dicts()
    else:
        splog.warning('Getting Allwise mags from SDSS MOS Targeting Product')

        catalog_to_allwise_path = get_Catalog('mos_target_catalog_to_allwise', release=release, V_TARG=V_TARG, no_remote=no_remote)
        allwise_path = get_Catalog('mos_target_allwise', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tp = duckdb.execute("""
                    SELECT c.catalogid, c.best, w.w1mpro, w.w2mpro, w.w3mpro, w.w4mpro
                    FROM read_parquet(?) c
                    JOIN read_parquet(?) w
                        ON c.target_id = w.cntr
                    WHERE c.catalogid IN ?
                """, [catalog_to_allwise_path, allwise_path, catalogids]).fetchdf().to_dict('records')
    results = Table(names = ('icatalogid','w1mpro','w2mpro','w3mpro','w4mpro'),
                    dtype=(int,float,float,float,float))
    for t in tp:
        if t['best'] is False: continue
        for key in t.keys():
            if t[key] is None:
                if key in ['w1mpro','w2mpro','w3mpro','w4mpro']:
                    t[key] = np.nan
        try:
            t['catalogid']
        except:
            t['catalogid'] = t['catalog']
        results.add_row((t['catalogid'],float(t['w1mpro']),float(t['w2mpro']),
                                        float(t['w3mpro']),float(t['w4mpro'])))
    
    if len(results) > 0:
        allwise = True
        search_table = join(search_table,results,keys='icatalogid', join_type='left')
    return allwise, search_table

def _get_gaiaDR4_twomass(u_s_table, sdssids, results, fps=True, db=True, release='sdsswork', 
                 no_remote=False, V_TARG='*'):
    # Get Gaia DR4 and twomass
    # HACK: Gaia DR4 once it becomes available -> This is a best guess at its setup

    if db:
        SDSS_ID_flat = orm.catalogdb.SDSS_ID_flat if orm.release == 'sdss5' else orm.catalogdb.SDSS_ID_TO_CATALOG
        CatToGaia_DR4 = orm.catalogdb.CatalogToGaia_DR4
        Gaia_DR4 = orm.catalogdb.Gaia_DR4
        TwoMassPSC = orm.catalogdb.TwoMassPSC
        C2TM = orm.catalogdb.CatalogToTwoMassPSC
        tp = SDSS_ID_flat.select(CatToGaia_DR4.catalogid, SDSS_ID_flat.sdss_id, \
                                Gaia_DR4.parallax,Gaia_DR4.pmra,Gaia_DR4.pmdec,Gaia_DR4.source_id.alias('gaia_id'), \
                                TwoMassPSC.j_m.alias('j2mass'),TwoMassPSC.h_m.alias('h2mass'),TwoMassPSC.k_m.alias('k2mass'))\
                         .join(CatToGaia_DR4, on=(SDSS_ID_flat.catalogid == CatToGaia_DR4.catalogid)).join(Gaia_DR4).switch(SDSS_ID_flat)\
                         .join(C2TM, on=(SDSS_ID_flat.catalogid == C2TM.catalogid)).join(TwoMassPSC).switch(SDSS_ID_flat)\
                         .where(SDSS_ID_flat.sdss_id.in_(sdssids)).dicts()
        
    else:
        splog.warning('Getting GAIA DR4 and TWOMASS mags from SDSS MOS Targeting Product')
        if orm.release == 'sdss5':
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_flat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        else:
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_to_catalog', release=release, V_TARG=V_TARG, no_remote=no_remote)
        cat_to_gaia_path = get_Catalog('mos_target_catalog_to_gaia_dr4_source', release=release, V_TARG=V_TARG, no_remote=no_remote)
        gaia_dr4_path  = get_Catalog('mos_target_gaia_dr4_source', release=release, V_TARG=V_TARG, no_remote=no_remote)
        c2tm_path = get_Catalog('mos_target_catalog_to_twomass_psc', release=release, V_TARG=V_TARG, no_remote=no_remote)
        twomass_path  = get_Catalog('mos_target_twomass_psc', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tp = duckdb.execute("""
                SELECT
                    cgaia.catalogid, s.sdss_id, g.parallax, g.pmra, g.pmdec, g.source_id AS gaia_id,
                    tm.j_m AS j2mass, tm.h_m AS h2mass, tm.k_m AS k2mass
                FROM read_parquet(?) s
                JOIN read_parquet(?) cgaia
                    ON s.catalogid = cgaia.catalogid
                JOIN read_parquet(?) g
                    ON cgaia.target_id = g.source_id
                JOIN read_parquet(?) c2tm
                    ON s.catalogid = c2tm.catalogid
                JOIN read_parquet(?) tm
                    ON c2tm.target_id = tm.pts_key
                WHERE s.sdss_id IN ?
            """, [
                sdss_id_flat_path,
                cat_to_gaia_path,
                gaia_dr4_path,
                c2tm_path,
                twomass_path,
                sdssids
            ]).fetchdf().to_dict('records')

    for t in tp:
        for key in t.keys():
            if t[key] is None:
                if key in ['parallax','pmra','pmdec','j2mass','h2mass','k2mass']:
                    t[key] = np.nan
                elif key in ['gaia_id']:
                    t[key] = -999
        cid = u_s_table[u_s_table['SDSS_ID'] == t['sdss_id']]['icatalogid'][0]
        if fps is True:
            results.add_row((cid,int(t['gaia_id']),float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))
        else:
            results.add_row((cid,float(t['parallax']),float(t['pmra']),float(t['pmdec']),int(t['gaia_id']),
                                float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))

    return results



def _get_gaiaDR3_twomass(u_s_table, sdssids, results, fps=True, db=True, release='sdsswork', 
                  no_remote=False, V_TARG='*'):
    # Get Gaia DR3 and Twomass
    if db:
        SDSS_ID_flat = orm.catalogdb.SDSS_ID_flat if orm.release == 'sdss5' else orm.catalogdb.SDSS_ID_TO_CATALOG
        CatToGaia_DR3 = orm.catalogdb.CatalogToGaia_DR3
        Gaia_DR3 = orm.catalogdb.Gaia_DR3
        TwoMassPSC = orm.catalogdb.TwoMassPSC
        C2TM = orm.catalogdb.CatalogToTwoMassPSC
        tp = SDSS_ID_flat.select(CatToGaia_DR3.catalogid, SDSS_ID_flat.sdss_id, \
                                Gaia_DR3.parallax,Gaia_DR3.pmra,Gaia_DR3.pmdec,Gaia_DR3.source_id.alias('gaia_id'), \
                                TwoMassPSC.j_m.alias('j2mass'),TwoMassPSC.h_m.alias('h2mass'),TwoMassPSC.k_m.alias('k2mass'))\
                         .join(CatToGaia_DR3, on=(SDSS_ID_flat.catalogid == CatToGaia_DR3.catalogid)).join(Gaia_DR3).switch(SDSS_ID_flat)\
                         .join(C2TM, on=(SDSS_ID_flat.catalogid == C2TM.catalogid)).join(TwoMassPSC).switch(SDSS_ID_flat)\
                         .where(SDSS_ID_flat.sdss_id.in_(sdssids)).dicts()
        
    else:
        splog.warning('Getting GAIA DR3 and TWOMASS mags from SDSS MOS Targeting Product')
        if orm.release == 'sdss5':
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_flat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        else:
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_to_catalog', release=release, V_TARG=V_TARG, no_remote=no_remote)
        cat_to_gaia_path = get_Catalog('mos_target_catalog_to_gaia_dr3_source', release=release, V_TARG=V_TARG, no_remote=no_remote)
        gaia_dr3_path  = get_Catalog('mos_target_gaia_dr3_source', release=release, V_TARG=V_TARG, no_remote=no_remote)
        c2tm_path = get_Catalog('mos_target_catalog_to_twomass_psc', release=release, V_TARG=V_TARG, no_remote=no_remote)
        twomass_path  = get_Catalog('mos_target_twomass_psc', release=release, V_TARG=V_TARG, no_remote=no_remote)
        tp = duckdb.execute("""
                SELECT
                    cgaia.catalogid, s.sdss_id, g.parallax, g.pmra, g.pmdec, g.source_id AS gaia_id,
                    tm.j_m AS j2mass, tm.h_m AS h2mass, tm.k_m AS k2mass
                FROM read_parquet(?) s
                JOIN read_parquet(?) cgaia
                    ON s.catalogid = cgaia.catalogid
                JOIN read_parquet(?) g
                    ON cgaia.target_id = g.source_id
                JOIN read_parquet(?) c2tm
                    ON s.catalogid = c2tm.catalogid
                JOIN read_parquet(?) tm
                    ON c2tm.target_id = tm.pts_key
                WHERE s.sdss_id IN ?
            """, [
                sdss_id_flat_path,
                cat_to_gaia_path,
                gaia_dr3_path,
                c2tm_path,
                twomass_path,
                sdssids
            ]).fetchdf().to_dict('records')

    for t in tp:
        for key in t.keys():
            if t[key] is None:
                if key in ['parallax','pmra','pmdec','j2mass','h2mass','k2mass']:
                    t[key] = np.nan
                elif key in ['gaia_id']:
                    t[key] = -999
        cid = u_s_table[u_s_table['SDSS_ID'] == t['sdss_id']]['icatalogid'][0]
        if fps is True:
            results.add_row((cid,int(t['gaia_id']),float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))
        else:
            results.add_row((cid,float(t['parallax']),float(t['pmra']),float(t['pmdec']),int(t['gaia_id']),
                                float(t['j2mass']),float(t['h2mass']),float(t['k2mass'])))

    return results

def get_mags_astrom(search_table, db = True, fps=False, fast=False, release='sdsswork', 
                    no_remote=False,V_TARG='*', sdss5=False, gaia_dr4=False):
    # Get external catalog magnitudes and astrometry
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    gaia = False
    GUV = False
    allwise = False
    twomass = False

    splog.info('Getting Magnitudes, IDs, and Astrometry')
    if len(search_table[search_table['icatalogid']!= -999]) == 0:
        return(search_table)
    u_s_table = search_table[search_table['icatalogid']!= -999].group_by('icatalogid')
    u_s_table = u_s_table[u_s_table.groups.indices[:-1]]
    catalogids = np.unique(search_table['icatalogid'].data).tolist()
    a_catalogids = np.asarray(catalogids)
    sdssids = np.unique(u_s_table['SDSS_ID'].data).tolist()

    while True:
        try:
            catalogids.remove(0)
        except:
            break

    if fps is True:
        results = Table(names = ('icatalogid','gaia_id','j2mass','h2mass','k2mass'),
                        dtype = (int,int,float,float,float))
        gaia_cols = ['gaia_id']
    else:
        results = Table(names = ('icatalogid','parallax','pmra','pmdec','gaia_id','j2mass','h2mass','k2mass'),
                        dtype = (int,float,float,float,int,float,float,float))
        gaia_cols = ['parallax','pmra','pmdec','gaia_id']

    if gaia_dr4:
        results = _get_gaiaDR4_twomass(u_s_table, sdssids, results, fps=fps, db=db, release=release, 
                            no_remote=no_remote, V_TARG=V_TARG)

    else:
        results = _get_gaiaDR3_twomass(u_s_table, sdssids, results, fps=fps, db=db, release=release, 
                            no_remote=no_remote, V_TARG=V_TARG)
                
    if sdss5:
        # Get Gaia and Twomass for pre-v1 targets
        results = pre_v1(search_table, catalogids, results, gaia_cols, db=db, fps=fps,
                         release=release, no_remote=no_remote, V_TARG=V_TARG)
    
    if len(results) > 0:
        gaia = True
        twomass = True
        search_table = join(search_table,results,keys='icatalogid',join_type='left')

    if not fast:
        if sdss5:
            GUV, search_table = _get_GUV(search_table, catalogids, db=db, release=release,
                                         no_remote=no_remote, V_TARG=V_TARG )

        allwise, search_table = _get_allwise(search_table, catalogids, db=db, release=release,
                                             no_remote=no_remote, V_TARG=V_TARG )
  
    if allwise is True:
        mag = search_table['WISE_MAG']
        mag[:,0] = search_table['w1mpro'].data.filled(fill_value=np.nan)
        mag[:,1] = search_table['w2mpro'].data.filled(fill_value=np.nan)
        mag[:,2] = search_table['w3mpro'].data.filled(fill_value=np.nan)
        mag[:,3] = search_table['w4mpro'].data.filled(fill_value=np.nan)
        search_table['WISE_MAG'] = mag
        search_table.remove_columns(['w1mpro','w2mpro','w3mpro','w4mpro'])

    if twomass is True:
        mag = search_table['TWOMASS_MAG']
        mag[:,0] = search_table['j2mass'].data.filled(fill_value=np.nan)
        mag[:,1] = search_table['h2mass'].data.filled(fill_value=np.nan)
        mag[:,2] = search_table['k2mass'].data.filled(fill_value=np.nan)
        search_table['TWOMASS_MAG'] = mag
        search_table.remove_columns(['j2mass','h2mass','k2mass'])

    if GUV is True:
        mag = search_table['GUVCAT_MAG']
        mag[:,0] = search_table['fuv'].data.filled(fill_value=np.nan)
        mag[:,1] = search_table['nuv'].data.filled(fill_value=np.nan)
        search_table['GUVCAT_MAG'] = mag
        search_table.remove_columns(['fuv','nuv'])
    
    return(search_table)

def get_FieldCadence(designID, rs_plan, db=True,release='sdsswork', V_TARG='*', no_remote=False):
    # Get Field Cadence, obsmode, designmode for a design_id and rs_pan
    # TODO: Check for SDSS6 updates
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    splog.info("Obtaining Field Cadence")
    if db:
        Field = orm.targetdb.Field
        Design = orm.targetdb.Design
        Version = orm.targetdb.Version
        d2f = orm.targetdb.DesignToField
        field = Field.select().join(d2f).join(Design).switch(Field)\
                        .join(Version).switch(Field).where(Design.design_id == designID)\
                        .where(Version.plan==rs_plan)
    else:
        splog.warning('Obtaining Field Cadence from SDSS MOS Targeting Product')
        field_path = get_Catalog('mos_target_field', release=release, V_TARG=V_TARG, no_remote=no_remote)
        d2f_path = get_Catalog('mos_target_design_to_field', release=release, V_TARG=V_TARG, no_remote=no_remote)
        design_path = get_Catalog('mos_target_design', release=release, V_TARG=V_TARG, no_remote=no_remote)
        version_path = get_Catalog('mos_target_targetdb_version', release=release, V_TARG=V_TARG, no_remote=no_remote)


        field = duckdb.execute("""
            SELECT f.*
            FROM read_parquet(?) f
            JOIN read_parquet(?) d2f ON f.pk = d2f.field_pk
            JOIN read_parquet(?) d   ON d2f.design_id = d.design_id
            JOIN read_parquet(?) v   ON f.version_pk = v.pk
            WHERE d.design_id = ?
            AND v.plan = ?
        """, [
            field_path,
            d2f_path,
            design_path,
            version_path,
            designID,
            rs_plan
        ]).fetchdf()


    if len(field) > 0:
            t = field[0]
            obsmode = t.cadence.obsmode_pk
            if obsmode is not None:
                obsmode = field[0].cadence.obsmode_pk[0]
            else:
                obsmode = ''
            splog.info(f'Fieldid: {t.field_id}'+'\n'+
                  f'    Version_pk:    {t.version.pk}'+'\n'+
                  f'    RS_tag:        {t.version.tag}'+'\n'+
                  f'    RS_plan:       {t.version.plan}'+'\n'+
                  f'    Field Cadence: {t.cadence.label}'+'\n'+
                  f'    ObsMode:       {obsmode}'
                 )
    elif (str(designID).strip() != '-999') & (str(rs_plan).strip().upper() != 'NA'):
        splog.info(f'Warning: No matching Field found for DesignID ({designID}) and RS_plan ({rs_plan})')
    else:
        splog.info(f'Warning: Invalid DesignID ({designID}) or RS_plan ({rs_plan})')    
    design = Design.select().where(Design.design_id == designID)
    design = design.dicts()
    if len(design) > 0:
        designmode = design[0]['design_mode']
    else:
        designmode = None
    if designmode is None:
        designmode = ''
        if str(designID).strip() != '-999':
            splog.info(f'Warning: No Design Mode found for DesignID ({designID})')
    if len(field) > 0:
        obsmode = field[0].cadence.obsmode_pk
        if obsmode is not None:
            obsmode = field[0].cadence.obsmode_pk[0]
        else:
            obsmode = ''
        return(field[0].cadence.label, obsmode, designmode)
    return('','','')

def target_tab_correction(search_table, db = True, release='sdsswork', V_TARG='*', no_remote=False):
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    carton_to_target_pk = search_table['carton_to_target_pk'].data.tolist()

    if db is True:
        if orm.targetdb.RevisedMagnitude.table_exists():
            RevisedMagnitude = orm.targetdb.RevisedMagnitude
            splog.info('Checking RevisedMagnitude Table')    
            tp = RevisedMagnitude.select().where(RevisedMagnitude.carton_to_target_pk.in_(carton_to_target_pk)).dicts()
        else:
            tp = []
    else:
        splog.info('Checking RevisedMagnitude Table from SDSS MOS Targeting Product')
        parquet_file = get_Catalog('mos_target_revised_magnitude', release=release, V_TARG=V_TARG, no_remote=no_remote)

        tp = duckdb.execute("""
                        SELECT carton_to_target_pk as carton_to_target, 
                            g, r, i, z, j, h, k, gaia_g, bp, rp, optical_prov
                        FROM read_parquet(?)
                        WHERE carton_to_target_pk IN ?
                """, [parquet_file, carton_to_target_pk]).fetchdf().to_dict('records')

    results = Table(names = ('carton_to_target_pk','mag_g','mag_r','mag_i','mag_z','mag_j','mag_h','mag_k',
                                'gaia_g','gaia_bp','gaia_rp','optical_prov_rev','v05_rev_mag'),
                    dtype = (int, float, float, float, float, float, float, float, float, float, float, object, bool))
    for t in tp:
        for key in t.keys():
            if t[key] is None:
                if key in ['g','r','i','z','j','h','k','gaia_g','bp','rp']:
                    t[key] = np.nan
                elif key in ['optical_prov']:
                    t[key] = ''
        results.add_row((t['carton_to_target'],float(t['g']),float(t['r']),float(t['i']),float(t['z']),
                            float(t['j']),float(t['h']),float(t['k']),float(t['gaia_g']),float(t['bp']),float(t['rp']),
                            t['optical_prov'], True))
    
    if len(results) > 0:
        splog.info('Updating Magnitudes from RevisedMagnitudes')
        search_table = join(search_table,results,keys='carton_to_target_pk', join_type='left')
        
        
        
        mag = search_table['mag'].data
        corrected = np.where(search_table['v05_rev_mag'].data == True)[0]
        splog.info(f'Updating {len(corrected)} rows')
        mag[corrected,1] = search_table['mag_g'].data[corrected]
        mag[corrected,2] = search_table['mag_r'].data[corrected]
        mag[corrected,3] = search_table['mag_i'].data[corrected]
        mag[corrected,4] = search_table['mag_z'].data[corrected]
        search_table['mag'] = mag

        magt = search_table['bp_mag']
        magt[corrected] = search_table['gaia_bp'].data[corrected]
        search_table['bp_mag'] = magt

        magt = search_table['rp_mag']
        magt[corrected] = search_table['gaia_rp'].data[corrected]
        search_table['rp_mag'] = magt

        magt = search_table['gaia_g_mag']
        magt[corrected] = search_table['gaia_g'].data[corrected]
        search_table['gaia_g_mag'] = magt

        magt = search_table['h_mag']
        magt[corrected] = search_table['mag_h'].data[corrected]
        search_table['h_mag'] = magt

        magt = search_table['optical_prov']
        magt[corrected] = search_table['optical_prov_rev'].data[corrected]
        search_table['optical_prov'] = magt

    return(search_table)


def get_SDSSID(search_table, db=True, release='sdsswork', V_TARG='*', no_remote=False):
    # using the catalogids, get the corresponding SDSS_IDs
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    splog.info('Getting SDSS_ID')
    catalogids = np.unique(search_table['icatalogid'].data).tolist()
    if db is True:
        SDSS_ID_flat = orm.catalogdb.SDSS_ID_flat if orm.release == 'sdss5' else orm.catalogdb.SDSS_ID_TO_CATALOG
        try:
            tp = SDSS_ID_flat.select(SDSS_ID_flat.catalogid, SDSS_ID_flat.sdss_id)\
                             .where(SDSS_ID_flat.catalogid.in_(catalogids)).dicts()
        except:
            splog._log.exception('Error getting SDSS_ID, trying again....')
            time.sleep(60)
            tp = SDSS_ID_flat.select(SDSS_ID_flat.catalogid, SDSS_ID_flat.sdss_id)\
                             .where(SDSS_ID_flat.catalogid.in_(catalogids)).dicts()
            
    else:
        splog.warning('Getting SDSS_IDs from SDSS MOS Targeting Product')
        if orm.release == 'sdss5':
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_flat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        else:
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_to_catalog', release=release, V_TARG=V_TARG, no_remote=no_remote)

        tp = duckdb.execute("""
            SELECT catalogid, sdss_id
            FROM read_parquet(?)
            WHERE catalogid IN ?
        """, [sdss_id_flat_path, catalogids]).fetchdf().to_dict('records')

    results = Table(names=('icatalogid','SDSS_ID'), dtype=(int,int))
    for t in tp:
        results.add_row((t['catalogid'],t['sdss_id']))

    if len(results) == 0:
        splog.info('Warning: No SDSS_ID matches found - Setting all SDSS_ID to -999')
        search_table['SDSS_ID'] = -999
        return(search_table)
    results.sort(['SDSS_ID'])
    results = unique(results, keys='icatalogid', keep='first')
    if len(results) > 0:
        search_table = join(search_table, results, keys='icatalogid',join_type='left')
    else:
        splog.info('Warning: No SDSS_ID matches found - Setting all SDSS_ID to -999')
        search_table['SDSS_ID'] = -999
    try:
        search_table['SDSS_ID'] = search_table['SDSS_ID'].filled(-999)
    except:
        pass
    sci_idx = ((search_table['category'] == 'science') & 
               (search_table['firstcarton'] != 'offset1') & #specifically excluded due to offset SDSS-V plate test targets where tweaked real targets
                (search_table['firstcarton'] != 'offset2') & #specifically excluded due to offset SDSS-V plate test targets where tweaked real targets
                (search_table['icatalogid'] != -999) &
                (search_table['icatalogid'] != 9007199254741720799)) #Test ToO target that is not in DB 
    if np.any(sci_idx):
        n_no_match = np.sum(search_table['SDSS_ID'][sci_idx] == -999)
        if n_no_match > 0:
            splog.info('Warning: SDSS_IDs not found for {} science targets'.format(n_no_match))

    return(search_table)


def get_AltCatids_v2(search_table, db=True, release='sdsswork', V_TARG='*', no_remote=False):
    """Add rank-1 catalog IDs, grouped by catalog version, to search_table."""

    logging.getLogger("peewee").setLevel(logging.CRITICAL + 1)
    splog.info("Getting all Catalogids for SDSS_IDs")

    sdssids = np.unique(search_table["SDSS_ID"].data).tolist()

    cid_version_map = {}
    crossmatch.load()
    for name, cmatch in crossmatch.mapping.items():
        cid_version_map[
            f"catalogid{cmatch['catversionpk']}"
        ] = f"CATALOGID_{name.upper()}"

    if db:
        splog.info("Getting rank-1 catalog IDs from sdss_id_to_catalog")

        SDSS_ID_To_Catalog = orm.catalogdb.SDSS_ID_To_Catalog

        source_rows = (SDSS_ID_To_Catalog.select(SDSS_ID_To_Catalog.sdss_id, 
                                                 SDSS_ID_To_Catalog.catalogid,
                                                 SDSS_ID_To_Catalog.version_id,)
                                          .where((SDSS_ID_To_Catalog.sdss_id.in_(sdssids))
                                                 & (SDSS_ID_To_Catalog.rank == 1))
                                          .dicts())

    else:
        splog.info("Getting rank-1 catalog IDs from the SDSS MOS Targeting Product")

        parquet_file = get_Catalog("sdss_id_to_catalog", release=release, 
                                   V_TARG=V_TARG, no_remote=no_remote)

        query = """
            SELECT
                sdss_id,
                catalogid,
                version_id
            FROM read_parquet(?)
            WHERE sdss_id IN ?
              AND rank = 1
        """

        df = duckdb.execute(query, [parquet_file, sdssids]).fetchdf()
        source_rows = df.to_dict("records")
        del df

    # Pivot long-form rows:
    #   sdss_id | catalogid | version_id
    # into the old SDSS_ID_stacked-style records:
    #   SDSS_ID | catalogid21 | catalogid31 | ...
    tp_by_sdss_id = {}
    found_catalogid_cols = set()

    for row in source_rows:
        sdss_id = row["sdss_id"]
        version_id = row["version_id"]
        catalogid = row["catalogid"]

        if sdss_id is None or version_id is None:
            continue

        catalogid_col = f"catalogid{int(version_id)}"
        found_catalogid_cols.add(catalogid_col)

        if sdss_id not in tp_by_sdss_id:
            tp_by_sdss_id[sdss_id] = {"SDSS_ID": int(sdss_id)}

        tp_by_sdss_id[sdss_id][catalogid_col] = catalogid

    tp = list(tp_by_sdss_id.values())

    # Include all known crossmatch versions, plus any unexpected version IDs
    # present in sdss_id_to_catalog.
    catalogid_cols = sorted(set(cid_version_map) | found_catalogid_cols)

    cols = ["SDSS_ID"] + list(cid_version_map.values())

    for col in sorted(found_catalogid_cols - set(cid_version_map)):
        splog.warning(f"Unexpected catalogid column {col} found in sdss_id_to_catalog")
        cols.append(col.upper())

    if tp:
        results = Table(names=cols, dtype=[int] * len(cols))

        for row in tp:
            output_row = {col: -999 for col in cols}
            output_row["SDSS_ID"] = row["SDSS_ID"]

            for catalogid_col in catalogid_cols:
                value = row.get(catalogid_col, -999)

                if value is None or (isinstance(value, (float, np.floating)) and np.isnan(value)):
                    value = -999

                output_col = cid_version_map.get(catalogid_col, catalogid_col.upper())
                output_row[output_col] = int(value)

            results.add_row(output_row)

        search_table = join(search_table, results, keys="SDSS_ID", join_type="left")

    else:
        # Preserve the expected output schema even when no IDs matched.
        for col in cols:
            if col != "SDSS_ID" and col not in search_table.colnames:
                search_table[col] = -999

    # Convert any masked join values to the standard sentinel.
    for col in cols:
        if col == "SDSS_ID" or col not in search_table.colnames:
            continue
        try:
            search_table[col] = search_table[col].filled(-999)
        except AttributeError:
            pass

    return search_table

def get_AltCatids(search_table, db=True, release='sdsswork', V_TARG='*', no_remote=False):
    # Get all Catalogids for all SDSS_IDs in the search_table
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    splog.info('Getting All Catalogids for SDSS_IDs')
    sdssids = np.unique(search_table['SDSS_ID'].data).tolist()

    cid_version_map = {}
    crossmatch.load()
    for name, cmatch in crossmatch.mapping.items():
        cid_version_map[f"catalogid{cmatch['catversionpk']}"] = f'CATALOGID_{name.upper()}'

    if db is True:
        SDSS_ID_stacked = orm.catalogdb.SDSS_ID_stacked
        cols = ['SDSS_ID']
        catalogid_cols = orm.get_columns(SDSS_ID_stacked, prefix="catalogid")
        splog.info(f"Getting matching {', '.join(catalogid_cols)}")

        tp = (SDSS_ID_stacked.select(SDSS_ID_stacked.sdss_id, *(getattr(SDSS_ID_stacked, col) for col in catalogid_cols))
                            .where(SDSS_ID_stacked.sdss_id.in_(sdssids)).dicts())
        
    else:
        splog.warning('Getting All Catalogids for SDSS_IDs from SDSS MOS Targeting Product')
        parquet_file = get_Catalog('mos_target_sdss_id_stacked', release=release, V_TARG=V_TARG, no_remote=no_remote)

        query = """
            SELECT
                sdss_id,
                COLUMNS('^catalogid[0-9]+$')
            FROM read_parquet(?)
            WHERE sdss_id IN ?
        """

        df = duckdb.execute( query, [parquet_file, sdssids]).fetchdf()
        catalogid_cols = [ col for col in df.columns if col.startswith("catalogid")]
        tp = df.to_dict("records")

        del df  # Free memory


    cols = ['SDSS_ID'] + list(cid_version_map.values())
    for col in catalogid_cols:
        if col not in cid_version_map:
            splog.info(f'Warning: Unexpected catalogid column {col} found in SDSS_ID_stacked table. ')
            cols.append(col)

    results = Table(names=cols, dtype=[int]*len(cols))
    for t in tp:
        for col in list(t):
            value = t.pop(col)

            if value is None or (
                isinstance(value, (float, np.floating)) and np.isnan(value)
            ):
                value = -999

            output_col = cid_version_map.get(col, col.upper())
            t[output_col] = int(value)

        results.add_row(t)
    if len(results) > 0:
        search_table = join(search_table, results, keys='SDSS_ID', join_type='left')
    else:
        for col in catalogid_cols:
            search_table[col.upper()] = -999

    for col in catalogid_cols:
        try:
            search_table[col] = search_table[col].filled(-999)
        except:
            pass
    return(search_table)

def get_targetflags(search_table, data, db=True, release='sdsswork', V_TARG='*', 
                    no_remote=False, quiet=False, fieldid=None, 
                    column = 'SDSS5_TARGET_FLAGS', vername = None):
    orm.swap(release = column.split('_')[0].lower())
    # Build/Get Targeting Flags for all targets in the search_table
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    warnings.filterwarnings("default", module="sdss_semaphore")

    sdssids = np.unique(search_table['SDSS_ID'].data).tolist()

    if db is True:
        SDSS_ID_flat = orm.catalogdb.SDSS_ID_flat if orm.release == 'sdss5' else orm.catalogdb.SDSS_ID_TO_CATALOG
        Target = orm.targetdb.Target
        CartonToTarget = orm.targetdb.CartonToTarget
        splog.info('Getting Targeting flags')
        if quiet: 
            logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
        for it in range(2):
            try:
                if orm._release == 'sdss5':
                    tp = SDSS_ID_flat.select(SDSS_ID_flat.sdss_id,CartonToTarget.carton_pk)\
                                    .join(Target, on=(SDSS_ID_flat.catalogid == Target.catalogid))\
                                    .join(CartonToTarget, on=(Target.pk == CartonToTarget.target_pk))\
                                    .where(SDSS_ID_flat.sdss_id.in_(sdssids)).tuples()
                else: #SDSS6 update to schema
                    tp = SDSS_ID_flat.select(SDSS_ID_flat.sdss_id,CartonToTarget.carton_pk)\
                                    .join(Target, on=(SDSS_ID_flat.catalogid == Target.catalogid))\
                                    .join(CartonToTarget, on=(Target.catalogid == CartonToTarget.catalogid))\
                                    .where(SDSS_ID_flat.sdss_id.in_(sdssids)).tuples()
            except:
                if it != 1:
                    splog._log.exception('Error getting Targeting Flags, trying again....')
                    time.sleep(60)

    else:
        splog.info('Getting Target flags from MOS Target Product')
        if orm.release == 'sdss5':
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_flat', release=release, V_TARG=V_TARG, no_remote=no_remote)
        else:
            sdss_id_flat_path = get_Catalog('mos_target_sdss_id_to_catalog', release=release, V_TARG=V_TARG, no_remote=no_remote)
        target_path = get_Catalog('mos_target_target', release=release, V_TARG=V_TARG, no_remote=no_remote)
        carton_to_target_path = get_Catalog('mos_target_carton_to_target', release=release, V_TARG=V_TARG, no_remote=no_remote)
        query = """
            SELECT
                s.sdss_id,
                c.carton_pk
            FROM read_parquet(?) s
            JOIN read_parquet(?) t
                ON s.catalogid = t.catalogid
            JOIN read_parquet(?) c
                ON t.target_pk = c.target_pk
            WHERE s.sdss_id IN ?
        """
        if 'SDSS5' not in column:  #SDSS6 update to schema
            query = query.replace('target_pk', 'catalogid')
        tp = duckdb.execute(query,
                            [sdss_id_flat_path, target_path, carton_to_target_path, sdssids]).fetchall()

    survey = column.split('_')[0]
    sdssc2bv = os.getenv(vername,None) if vername is not None else None
    SDSSC2BV, survey, sem_opts = get_TargetingFlags_meta(verbose=True, sdssc2bv = sdssc2bv, 
                                                         survey=survey)
    vername = sem_opts.get('VER_NAME','SDSSC2BV')
    if len(tp) == 0:
        if fieldid is not None:
            try: 
                fieldid = int(fieldid)
                if int(fieldid) > 0:
                    splog.info('No Matching Targets')
            except: 
                splog.info('No Matching Targets')


        search_table[column] = Column(name = column,
                                      dtype = 'uint8', shape=(1,),
                                      length=len(search_table)).astype(object)
        search_table[vername] = Column(SDSSC2BV, name = vername, dtype = object)

        

        data[column] = Column(name = column,
                              dtype = "uint8",shape=(1,),
                              length=len(data)).astype(object)#, shape = (,F))
        data[vername] = Column(name = vername, dtype = object)
        return(search_table, data, vername)

    manual_counts = {}
    flags_dict = {}
    pks_dict = {}
    for sdss_id, carton_pk in tp:
        try:
            flags_dict[sdss_id]
            pks_dict[sdss_id]
        except KeyError:
            if survey == 'SDSS5':
                flags_dict[sdss_id] = TargetingFlags(**sem_opts)
            elif survey == 'SDSS6':
                flags_dict[sdss_id] = SDSS6_TargetingFlags(**sem_opts)
            pks_dict[sdss_id] = []

        try:
            pks_dict[sdss_id].append(carton_pk)
            flags_dict[sdss_id].set_bit_by_carton_pk(0, carton_pk) # 0 since this is the only object
            manual_counts.setdefault(carton_pk, set())
            manual_counts[carton_pk].add(sdss_id)
        except Exception as e:
            pass
    # Now we will create two columns:
    # - one for all our source identifiers
    # - one for all our targeting flags

    sdss_ids = list(flags_dict.keys())
    if survey == 'SDSS5':
        flags =TargetingFlags(list(flags_dict.values()),**sem_opts)
    elif survey == 'SDSS6':
        flags =SDSS6_TargetingFlags(list(flags_dict.values()),**sem_opts)

    # A sanity check.
    for carton_pk, count in flags.count_by_attribute("carton_pk", skip_empty=True).items():
        assert count == len(manual_counts[carton_pk])
                
    N, F = flags.array.shape
    results = Table() 
    results.add_column(sdss_ids, name = 'SDSS_ID')
    results.add_column(flags.array, name = column)
    
    results[vername] = Column(SDSSC2BV, name = vername, dtype = object)
    
    if data is not None:
        data[column] = Column(name = column, dtype = f"{F}B")
        data[vername] = Column(name = vername, dtype = object)
    search_table = join(search_table, results, keys='SDSS_ID',join_type='left')
    STF = search_table[column]
    sdssids = search_table['SDSS_ID'].data
    STF[np.where(sdssids == -999)[0]] = np.zeros(F, dtype='uint8')
    search_table[column] = STF
    return(search_table, data, vername)

def get_CartonInfo(search_table, db=True, release='sdsswork', V_TARG='*', no_remote=False):
    # Get Carton and Mapper info for all targets in the search_table from the carton_to_target entry
    logging.getLogger("peewee").setLevel(logging.CRITICAL+1)
    carton_to_target_pk = search_table['carton_to_target_pk'].data.tolist()
    if db is True:
        CartonToTarget = orm.targetdb.CartonToTarget
        Carton = orm.targetdb.Carton
        Version = orm.targetdb.Version
        if orm.release == 'sdss5':
            Mapper = orm.targetdb.Mapper
            results = Table(names = ('carton_to_target_pk', 'program_db', 'carton', 'CatVersion', 'mapper'),
                            dtype = (int, object, object, object, object))
        else:
            Mapper = orm.targetdb.Explorer
            results = Table(names = ('carton_to_target_pk', 'program_db', 'carton', 'CatVersion', 'explorer'),
                            dtype = (int, object, object, object, object))

        tp = CartonToTarget.select(CartonToTarget.pk,Carton.program, Carton.carton, Version.plan, Mapper.label).join(Carton).join(Version).\
                            switch(Carton).join(Mapper).where(CartonToTarget.pk.in_(carton_to_target_pk)).dicts()
        
    else:
        splog.warning('Getting Carton and Mapper info from SDSS MOS Targeting Product')

        carton_to_target_path = get_Catalog('mos_target_carton_to_target', release=release, V_TARG=V_TARG, no_remote=no_remote)
        carton_path = get_Catalog('mos_target_carton', release=release, V_TARG=V_TARG, no_remote=no_remote)
        version_path = get_Catalog('mos_target_targetdb_version', release=release, V_TARG=V_TARG, no_remote=no_remote)
        if orm.release == 'sdss5':
            mapper_path = get_Catalog('mos_target_mapper', release=release, V_TARG=V_TARG, no_remote=no_remote)
            query = """
                SELECT ctt.carton_to_target_pk as pk, c.program, c.carton, v.plan, m.label
                FROM read_parquet(?) ctt
                JOIN read_parquet(?) c
                    ON ctt.carton_pk = c.carton_pk
                JOIN read_parquet(?) v
                    ON c.version_pk = v.pk
                JOIN read_parquet(?) m
                    ON c.mapper_pk = m.pk
                WHERE ctt.carton_to_target_pk IN ?
            """
            results = Table(names = ('carton_to_target_pk', 'program_db', 'carton', 'CatVersion', 'mapper'),
                            dtype = (int, object, object, object, object))
        else:
            mapper_path = get_Catalog('mos_target_explorer', release=release, V_TARG=V_TARG, no_remote=no_remote)
            query = """
                SELECT ctt.carton_to_target_pk as pk, c.program, c.carton, v.plan, m.label
                FROM read_parquet(?) ctt
                JOIN read_parquet(?) c
                    ON ctt.carton_pk = c.carton_pk
                JOIN read_parquet(?) v
                    ON c.version_pk = v.pk
                JOIN read_parquet(?) m
                    ON c.explorer_pk = m.pk
                WHERE ctt.carton_to_target_pk IN ?
            """
            results = Table(names = ('carton_to_target_pk', 'program_db', 'carton', 'CatVersion', 'explorer'),
                            dtype = (int, object, object, object, object))

        tp = duckdb.execute(query, [
                carton_to_target_path,
                carton_path,
                version_path,
                mapper_path,
                carton_to_target_pk
            ]).fetchdf().to_dict('records')

        

    for t in tp:
        for key in t.keys():
            if t[key] is None:
                if key in ['program','carton','plan','label']:
                    t[key] = ''
        results.add_row((t['pk'],t['program'],t['carton'],t['plan'],t['label']))

    for c2t in np.array(carton_to_target_pk):
        if c2t in results['carton_to_target_pk'].data:
            carton_to_target_pk.remove(c2t)

    if db:
        tp = CartonToTarget.select(CartonToTarget.pk,Carton.program, Carton.carton, Version.plan).join(Carton).join(Version).\
                            switch(Carton).where(CartonToTarget.pk.in_(carton_to_target_pk)).dicts()
        
    else:
        tp = duckdb.execute("""
                SELECT ctt.carton_to_target_pk as pk, c.program, c.carton, v.plan
                FROM read_parquet(?) ctt
                JOIN read_parquet(?) c
                    ON ctt.carton_pk = c.carton_pk
                JOIN read_parquet(?) v
                    ON c.version_pk = v.pk
                WHERE ctt.carton_to_target_pk IN ?
            """, [
                carton_to_target_path,
                carton_path,
                version_path,
                carton_to_target_pk
            ]).fetchdf().to_dict('records')
    for t in tp:
        for key in t.keys():
            if t[key] is None:
                if key in ['program','carton','plan','label']:
                    t[key] = ''
        results.add_row((t['pk'],t['program'],t['carton'],t['plan'],''))
    if len(results) > 0:
        search_table = join(search_table,results,keys='carton_to_target_pk', join_type='left')

    return(search_table)

