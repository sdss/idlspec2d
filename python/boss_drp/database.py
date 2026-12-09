# boss_drp/database.py
from importlib import import_module
from boss_drp.field.generations import generations
from boss_drp import idlspec2d_dir, __version__ as drpver
from boss_drp.utils.splog import splog
from pathlib import Path
from os import getenv
import re
from ruamel.yaml import YAML
yaml = YAML()

class _ORMModule:
    """A live proxy for one ORM module, e.g. targetdb."""

    def __init__(self, orm, name):
        self._orm = orm
        self._name = name

    def _get_module(self):
        return self._orm._load_module(self._name)

    def __getattr__(self, attribute):
        return getattr(self._get_module(), attribute)


class ORM:
    _valid_releases = {"sdss5", "sdss6"}

    _aliases = {"cat": "catalogdb", "targ": "targetdb"}


    def __init__(self, release="sdss5"):
        self._release = None
        self._module_cache = {}
        self.swap(release)

    @property
    def release(self):
        return self._release

    def swap(self, release=None, MJD=None, obs=None, field=None, generation=None, debug = False):
        """Select the ORM family for all future ORM lookups."""
        if field is not None:
            if int(field) <= 0:
                field = None
        if MJD is not None and obs is not None:
            generation = generations.find_generation(mjd=MJD, obs=obs)
        if field is not None and obs is not None:
            generation = generations.find_generation(fieldid=field, obs=obs)
        if generation is not None:
            if 'sdss6' in generation:
                release = 'sdss6'
            elif ('sdss5' in generation) or ('sdssv' in generation):
                release = 'sdss5'
            elif 'sdss6' in generation: 
                release = 'sdss6'
        elif release == 'sdssv':
            release = 'sdss5'
        if release is not None:
            release = release.lower()
        
        if release not in self._valid_releases:
            splog.debug(f"Generation:{generation}")
            splog.debug(f'MJD:{MJD} obs:{obs} field:{field}')
            raise ValueError(f"Unknown ORM release: {release!r}")
        if debug and (release != self._release):
            splog.info(f'Using {release!r} ORM')
        self._release = release

    def _load_module(self, name):
        if not name.isidentifier():
            raise AttributeError(f"Invalid ORM module name: {name!r}")

        key = (self._release, name)

        if key not in self._module_cache:
            self._module_cache[key] = import_module(
                f"sdssdb.peewee.{self._release}db.{name}"
            )

        return self._module_cache[key]

    def get_columns(self, model, prefix=None):
        """Return the actual columns present in the database table for a model."""
        database = model._meta.database
        table_name = model._meta.table_name
        schema = model._meta.schema or "public"

        query = """
            SELECT column_name
            FROM information_schema.columns
            WHERE table_schema = %s
              AND table_name = %s
            ORDER BY ordinal_position
        """

        rows = database.execute_sql(query, (schema, table_name))
        columns = [row[0] for row in rows]

        if prefix is not None:
            columns = [
                column for column in columns
                if column.startswith(prefix)
            ]

        return columns

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        name = self._aliases.get(name, name)
        return _ORMModule(self, name)




orm = ORM()


class Crossmatch:
    def __init__(self):
        self.mapping = None
        self._mapping_file = None
        self._updated = False
        self._paths = [Path(getenv('BOSS_SPECTRO_REDUX')) / getenv('RUN2D','drpver'),'config'/'crossmatch.yml',
                       Path('~').expanduser() / '.config'/'sdss'/'crossmatch.yml',
                       Path(idlspec2d_dir) / 'python'/'boss_drp'/'etc' / 'crossmatch.yml']
    def version2name(self, version):
        if self.mapping is None:
            self.load()
        for name, vermap in self.mapping.items():
            match = any(
                re.fullmatch(re.escape(p).replace(r"\*", ".*"), version)
                for p in vermap['catversion']
            )
            if match: 
                return name
        splog.warning(f'Missing name for CATALOGDB version {version}')
        return version
    def name2versionpk(self, name):
        if self.mapping is None:
            self.load()
        _name = name.lower().replace('catalogid_','')
        ver = self.mapping.get(_name,{}).get('catversionpk', _name) 
        if ver == _name:
            splog.warning(f'Missing CATALOGDB Crossmatch name {name}')
        return ver
    def name2version(self, name):
        if self.mapping is None:
            self.load()
        _name = name.lower().replace('catalogid_','')
        ver = self.mapping.get(_name,{}).get('catversion', _name) 
        if ver == _name:
            splog.warning(f'Missing CATALOGDB Crossmatch name {name}')
        return ver
    def load(self):

        for i, p in enumerate(self._paths):
            if p.exists():
                self._mapping_file = p
                with open(p) as f:
                    self.mapping = yaml.load(f)
                    self._updated = False if i == len(_paths) -1 else True
                break

    def get_mapping(self):
        mapping = {}
        for name, row in self.mapping.items():
            mapping[f"catalogid{row['catversion']}"] = f'CATALOGID_{name}'
        return mapping

    def update_mapping(self, verbose=False):
        self.load()

        catversionpks = []
        for v, meta in self.mapping.items():
            catversionpks.append(meta['catversionpk'])
            
        version = orm.catalogdb.Version
        query = version.select().where(version.id.not_in(catversionpks)).dicts()
        for row in query:
            if row['plan'] == '0.1.0':
                name = 'v0'
            else:
                parts = row['plan'].split(".")
                while len(parts) > 1 and parts[-1] == "0":
                    parts.pop()
                name = "v"+"p".join(parts)

            self.mapping[name] = {'catversion':[row['plan']],
                                  'catversionpk':row['id'],
                                  'description':row['tag'],}
            if verbose:
                print(self.mapping[name])
        if not self._updated:
            with self._mapping_file.open("w") as f:
                yaml.dump(self.mapping,f)
        elif ((getenv('BOSS_SPECTRO_REDUX', None) is None) or 
              (getenv('RUN2D', None) is None)):
            self._paths[1].parent.mkdir(parents=True, exist_ok = True)
            with self._paths[1].open("w") as f:
                yaml.dump(self.mapping,f)  
        else:                
            self._paths[0].parent.mkdir(parents=True, exist_ok = True)
            with self._paths[1].open("w") as f:
                yaml.dump(self.mapping,f)  
crossmatch = Crossmatch()
