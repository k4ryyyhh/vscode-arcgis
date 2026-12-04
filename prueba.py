import importlib
import sqlite3
import math
import struct
import sys
from collections import Counter
from datetime import date, datetime, time
from pathlib import Path


DB_PATH = Path(__file__).with_name("tracker.db")

ECOLI_COLUMNS = ("E_COLI_Average_Manual__c", "E_COLI_Average__c")
IDENTITY_COLUMNS = (
	"Air_Temperature_C__c",
	"Citizen_Scientists_Name__c",
	"Dissolved_Oxygen_Average_Manual__c",
	"Dissolved_Oxygen_mg_L_1st_titration__c",
	"Dissolved_Oxygen_mg_L_2nd_titration__c",
	"Dissolved_Oxygen_mg_L_Average__c",
	"E_COLI_Average_Manual__c",
	"E_COLI_Average__c",
	"Rainfall_Total_inches_in_last_3_days__c",
	"Sample_Depth_meters__c",
	"Secchi_Disk_Transparency_meters__c",
	"Site_Description__c",
	"Temperature__c",
	"Total_Depth_meters__c",
	"Water_Temperature__c",
	"pH_standard_units__c",
	"Secchi_Disk_Modifier__c",
	"Secchi_Disk_Transparency_Appears__c",
	"Secchi_Disk_Transparency_Disappears__c",
	"Conductivity",
	"Days_Since_Last_Significant_Rainfall_",
	"SampleDate",
	"SampleTime",
	"TransparencyTube",
	"SiteID",
	"DateYear",
)


def _is_present(value):
	if value is None:
		return False
	return not (isinstance(value, str) and not value.strip())


def _number(value):
	if isinstance(value, bool) or not _is_present(value):
		return None
	try:
		number = float(value)
	except (TypeError, ValueError):
		return None
	return number if math.isfinite(number) else None


def _json_value(value):
	if isinstance(value, (date, datetime, time)):
		return value.isoformat()
	return value


def _identity_value(value, column):
	if not _is_present(value):
		return None
	if column == "SampleTime":
		if isinstance(value, datetime):
			return value.time().isoformat()
		if isinstance(value, time):
			return value.isoformat()
		if isinstance(value, str):
			try:
				return time.fromisoformat(value.strip()).isoformat()
			except ValueError:
				try:
					return datetime.fromisoformat(value.strip()).time().isoformat()
				except ValueError:
					return value
	if column == "SampleDate":
		if isinstance(value, datetime):
			return value.date().isoformat()
		if isinstance(value, date):
			return value.isoformat()
		if isinstance(value, str):
			try:
				return datetime.fromisoformat(value.strip()).date().isoformat()
			except ValueError:
				try:
					return date.fromisoformat(value.strip()).isoformat()
				except ValueError:
					return value
	if isinstance(value, datetime):
		if value.time() == time.min:
			return value.date().isoformat()
		return value.isoformat()
	if isinstance(value, (date, time)):
		return value.isoformat()
	if isinstance(value, float) and not math.isfinite(value):
		return repr(value)
	return value


def _identity_key(values):
	return tuple(
		_identity_value(value, column)
		for column, value in zip(IDENTITY_COLUMNS, values)
	)


def _site_key(value):
	if not _is_present(value):
		return None
	if isinstance(value, float) and value.is_integer():
		value = int(value)
	return str(value).strip()


def _target_value(value, column, field, source_values):
	if value is None:
		return value
	if field.type == "Date":
		if column == "SampleTime":
			if isinstance(value, datetime):
				return value
			if isinstance(value, time):
				sample_date = source_values.get("SampleDate")
				if isinstance(sample_date, datetime):
					sample_date = sample_date.date()
				if isinstance(sample_date, str):
					try:
						sample_date = date.fromisoformat(sample_date.strip())
					except ValueError:
						sample_date = None
				if not isinstance(sample_date, date):
					sample_date = date(1899, 12, 30)
				return datetime.combine(sample_date, value)
			if isinstance(value, str):
				try:
					parsed_time = time.fromisoformat(value.strip())
				except ValueError:
					try:
						return datetime.fromisoformat(value.strip())
					except ValueError:
						return value
				return _target_value(parsed_time, column, field, source_values)
		if column == "SampleDate":
			if isinstance(value, datetime):
				return value
			if isinstance(value, date):
				return datetime.combine(value, time.min)
			if isinstance(value, str):
				try:
					return datetime.fromisoformat(value.strip())
				except ValueError:
					try:
						return datetime.combine(
							date.fromisoformat(value.strip()), time.min
						)
					except ValueError:
						return value
	if field.type == "String":
		if isinstance(value, (date, datetime, time)):
			return value.isoformat()
		if isinstance(value, float) and value.is_integer():
			return str(int(value))
		return str(value)
	if field.type in {"SmallInteger", "Integer", "BigInteger"}:
		number = float(value)
		if not number.is_integer():
			raise ValueError(
				f"Value {value!r} for '{column}' is not a whole number."
			)
		return int(number)
	if field.type in {"Single", "Double"}:
		number = float(value)
		if field.type == "Single":
			return struct.unpack("f", struct.pack("f", number))[0]
		return number
	return value


def _field_map(arcpy, dataset):
	return {field.name.casefold(): field for field in arcpy.ListFields(dataset)}


def _ensure_text_field(arcpy, dataset, field_name, length):
	fields = _field_map(arcpy, dataset)
	existing = fields.get(field_name.casefold())
	if existing is not None:
		if existing.type != "String":
			raise ValueError(
				f"Field '{existing.name}' in the target must be a text field."
			)
		if existing.length < length:
			raise ValueError(
				f"Field '{existing.name}' in the target must be at least "
				f"{length} characters long."
			)
		return existing.name

	arcpy.management.AddField(
		dataset, field_name, "TEXT", field_length=length
	)
	return _field_map(arcpy, dataset)[field_name.casefold()].name


def _clean_sample(headers, values):
	record = {header: _json_value(value) for header, value in zip(headers, values)}
	cleaned = dict(record)
	flags = []

	conductivity = _number(record.get("Conductivity"))
	if conductivity is not None and not 200 <= conductivity <= 1999:
		flags.append(f"Conductivity: {conductivity:g} is outside 200-1999 uS/cm.")

	if (_is_present(record.get("Sample_Depth_meters__c"))
			and not _is_present(record.get("Total_Depth_meters__c"))):
		flags.append("Depth: sample depth is present but total depth is missing.")

	air_temp = _number(record.get("Air_Temperature_C__c"))
	water_temp = _number(record.get("Water_Temperature__c"))
	if air_temp is not None and water_temp is not None and air_temp == water_temp:
		flags.append("Temperature: air and water temperatures are identical; add context.")

	rainfall = _number(record.get("Rainfall_Total_inches_in_last_3_days__c"))
	days_since_rain = _number(
		record.get("Days_Since_Last_Significant_Rainfall_")
	)
	if rainfall is not None and rainfall > 0 and days_since_rain is not None:
		if days_since_rain > 3:
			flags.append(
				"Rainfall: rain is reported although days since significant rain is > 3."
			)

	for column in ECOLI_COLUMNS:
		value = record.get(column)
		if value is not None and _number(value) == 0:
			cleaned[f"{column}_Cleaned"] = "<1"
			flags.append(f"E. coli: {column} was 0; cleaned value set to <1.")
		elif column in record:
			cleaned[f"{column}_Cleaned"] = value

	cleaned["QA_Flags"] = " | ".join(flags)
	return record, cleaned, flags


def import_excel(source_path, target_path, site_layer, arcpy):
	try:
		from openpyxl import load_workbook
	except ImportError as exc:
		raise RuntimeError(
			"Excel import requires openpyxl. Install it with: "
			"python -m pip install -r requirements.txt"
		) from exc

	source_path = Path(source_path).expanduser().resolve()
	if not source_path.is_file():
		raise FileNotFoundError(f"Workbook not found: {source_path}")
	if source_path.suffix.lower() != ".xlsx":
		raise ValueError("Please provide an .xlsx workbook.")

	if not arcpy.Exists(target_path):
		raise FileNotFoundError(f"Target feature class not found: {target_path}")
	if not arcpy.Exists(site_layer):
		raise FileNotFoundError(f"Site feature layer not found: {site_layer}")

	target_description = arcpy.Describe(target_path)
	site_description = arcpy.Describe(site_layer)
	if not getattr(target_description, "shapeType", None):
		raise ValueError("The target must be a spatial feature class.")
	if not getattr(site_description, "shapeType", None):
		raise ValueError("The site input must be a spatial feature layer.")
	if target_description.shapeType != site_description.shapeType:
		raise ValueError(
			"The target and site feature layer must have the same geometry type."
		)
	target_spatial_reference = target_description.spatialReference
	site_spatial_reference = site_description.spatialReference
	target_sr_code = target_spatial_reference.factoryCode
	site_sr_code = site_spatial_reference.factoryCode
	if target_sr_code and site_sr_code:
		spatial_reference_mismatch = target_sr_code != site_sr_code
	else:
		spatial_reference_mismatch = (
			target_spatial_reference.exportToString()
			!= site_spatial_reference.exportToString()
		)
	if spatial_reference_mismatch:
		raise ValueError(
			"The target and site feature layer must use the same spatial reference."
		)

	target_fields = _field_map(arcpy, target_path)
	missing_target_fields = [
		column for column in IDENTITY_COLUMNS
		if column.casefold() not in target_fields
	]
	if missing_target_fields:
		raise ValueError(
			"Target feature class is missing identity fields: "
			+ ", ".join(missing_target_fields)
		)

	site_fields = _field_map(arcpy, site_layer)
	site_id_field = site_fields.get("siteid")
	if site_id_field is None:
		raise ValueError("The site feature layer must contain a 'SiteID' field.")

	workbook = load_workbook(source_path)
	output_path = source_path.with_name(
		f"{source_path.stem}_cleaned{source_path.suffix}"
	)
	total_rows = 0
	total_flags = Counter()
	data_sheets = 0
	try:
		records = []
		for worksheet in workbook.worksheets:
			raw_headers = next(
				worksheet.iter_rows(min_row=1, max_row=1, values_only=True),
				(),
			)
			headers = [
				str(value).strip() if value is not None else ""
				for value in raw_headers
			]
			while headers and not headers[-1]:
				headers.pop()
			if not headers:
				continue
			if any(not header for header in headers):
				raise ValueError(
					f"Worksheet '{worksheet.title}' has a blank column header."
				)
			if len({header.casefold() for header in headers}) != len(headers):
				raise ValueError(
					f"Worksheet '{worksheet.title}' has duplicate column headers."
				)

			header_index = {header: index for index, header in enumerate(headers)}
			if "SiteID" not in header_index and "SampleDate" not in header_index:
				continue
			missing_identity_columns = [
				column for column in IDENTITY_COLUMNS if column not in header_index
			]
			if missing_identity_columns:
				raise ValueError(
					f"Worksheet '{worksheet.title}' is missing identity columns: "
					+ ", ".join(missing_identity_columns)
				)
			derived_headers = {
				f"{column}_Cleaned" for column in ECOLI_COLUMNS
			} | {"QA_Flags"}
			unsupported_headers = [
				header for header in headers
				if header not in IDENTITY_COLUMNS
				and header.casefold() != "objectid"
				and header not in derived_headers
			]
			if unsupported_headers:
				raise ValueError(
					f"Worksheet '{worksheet.title}' has unsupported columns: "
					+ ", ".join(unsupported_headers)
				)
			data_sheets += 1

			derived_headers = [
				f"{column}_Cleaned" for column in ECOLI_COLUMNS
			] + ["QA_Flags"]
			output_headers = headers + [
				header for header in derived_headers if header not in header_index
			]
			for column_number, header in enumerate(output_headers, start=1):
				worksheet.cell(row=1, column=column_number, value=header)
			output_index = {
				header: index + 1 for index, header in enumerate(output_headers)
			}

			for row_number in range(2, worksheet.max_row + 1):
				values = [
					worksheet.cell(row=row_number, column=index + 1).value
					for index in range(len(headers))
				]
				if not any(_is_present(value) for value in values):
					continue
				raw_record, cleaned_record, flags = _clean_sample(headers, values)
				site_key = _site_key(raw_record.get("SiteID"))
				if site_key is None:
					raise ValueError(
						f"Worksheet '{worksheet.title}', row {row_number} has no SiteID."
					)
				for header in derived_headers:
					worksheet.cell(
						row=row_number,
						column=output_index[header],
						value=cleaned_record.get(header, ""),
					)
				source_values = dict(zip(headers, values))
				identity_values = [
					_target_value(
						source_values[column],
						column,
						target_fields[column.casefold()],
						source_values,
					)
					for column in IDENTITY_COLUMNS
				]
				records.append({
					"values": source_values,
					"identity_key": _identity_key(identity_values),
					"cleaned": cleaned_record,
					"site_key": site_key,
				})
				total_rows += 1
				for flag in flags:
					total_flags[flag.split(":", 1)[0]] += 1

		if not data_sheets:
			raise ValueError(
				"No worksheet contains the required sample identity columns."
			)

		target_identity_fields = [
			target_fields[column.casefold()].name for column in IDENTITY_COLUMNS
		]
		existing_keys = set()
		with arcpy.da.SearchCursor(target_path, target_identity_fields) as cursor:
			for values in cursor:
				existing_keys.add(_identity_key(values))

		new_records = []
		duplicate_rows = 0
		for record in records:
			if record["identity_key"] in existing_keys:
				duplicate_rows += 1
				continue
			existing_keys.add(record["identity_key"])
			new_records.append(record)

		site_geometries = {}
		needed_site_keys = {record["site_key"] for record in new_records}
		if needed_site_keys:
			with arcpy.da.SearchCursor(
				site_layer, [site_id_field.name, "SHAPE@"]
			) as cursor:
				for site_id, geometry in cursor:
					key = _site_key(site_id)
					if key not in needed_site_keys:
						continue
					if key in site_geometries:
						raise ValueError(
							f"SiteID '{site_id}' is not unique in the site layer."
						)
					if geometry is None:
						raise ValueError(
							f"SiteID '{site_id}' has no geometry in the site layer."
						)
					site_geometries[key] = geometry

			missing_sites = sorted(needed_site_keys - site_geometries.keys())
			if missing_sites:
				raise ValueError(
					"Could not find these SiteID values in the site layer: "
					+ ", ".join(missing_sites)
				)

		review_title = "QA Review"
		suffix = 2
		while review_title in workbook.sheetnames:
			review_title = f"QA Review {suffix}"
			suffix += 1
		review = workbook.create_sheet(review_title)
		review.append(["Check", "Result", "Flag count"])
		review.append([
			"Conductivity",
			"Flag values outside 200-1999 uS/cm; original values are preserved.",
			total_flags["Conductivity"],
		])
		review.append([
			"Sample depth / total depth",
			"Flag sample depth when total depth is blank.",
			total_flags["Depth"],
		])
		review.append([
			"Air / water temperature",
			"Flag identical values for review; no automatic correction.",
			total_flags["Temperature"],
		])
		review.append([
			"Precipitation consistency",
			"Flag positive rainfall when days since significant rain is > 3.",
			total_flags["Rainfall"],
		])
		review.append([
			"E. coli zero values",
			"Write <1 in the cleaned column; original value is preserved.",
			total_flags["E. coli"],
		])

		workbook.save(output_path)

		added_rows = 0
		if new_records:
			cleaned_fields = [
				_ensure_text_field(
					arcpy, target_path, f"{column}_Cleaned", 100
				)
				for column in ECOLI_COLUMNS
			]
			qa_field = _ensure_text_field(arcpy, target_path, "QA_Flags", 2000)
			insert_fields = target_identity_fields + cleaned_fields + [
				qa_field,
				"SHAPE@",
			]
			with arcpy.da.InsertCursor(target_path, insert_fields) as cursor:
				for record in new_records:
					source_values = record["values"]
					cleaned_values = [
						record["cleaned"].get(f"{column}_Cleaned")
						for column in ECOLI_COLUMNS
					]
					cleaned_values = [
						None if value is None else str(value)
						for value in cleaned_values
					]
					cursor.insertRow(
						[
							_target_value(
								source_values[column],
								column,
								target_fields[column.casefold()],
								source_values,
							)
							for column in IDENTITY_COLUMNS
						]
						+ cleaned_values
						+ [record["cleaned"]["QA_Flags"],
						   site_geometries[record["site_key"]]]
					)
					added_rows += 1
	finally:
		workbook.close()

	arcpy.AddMessage(f"Scanned {total_rows} non-empty sample rows.")
	arcpy.AddMessage(f"Added {added_rows} new records to {target_path}.")
	arcpy.AddMessage(f"Skipped {duplicate_rows} records already in the target.")
	arcpy.AddMessage(f"Saved cleaned workbook: {output_path}")


def connect():
	db = sqlite3.connect(DB_PATH)
	db.row_factory = sqlite3.Row
	db.execute(
		"""CREATE TABLE IF NOT EXISTS records (
			id INTEGER PRIMARY KEY AUTOINCREMENT,
			name TEXT NOT NULL,
			category TEXT DEFAULT '',
			details TEXT DEFAULT '',
			status TEXT DEFAULT 'open',
			due_date TEXT DEFAULT '',
			created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
		)"""
	)
	return db


def show_records(rows):
	if not rows:
		print("No matching records found.")
		return
	for row in rows:
		print(
			f"#{row['id']} | {row['name']} | {row['category']} | "
			f"{row['status']}"
		)
		if row["details"]:
			print(f"  {row['details']}")


def category_command(message):
	aliases = {
		"core": "core",
		"adv": "adv",
		"e. coli": "e_coli",
		"e coli": "e_coli",
		"ecoli": "e_coli",
		"rip": "rip",
		"ob": "ob",
	}
	return aliases.get(message.strip().lower())


def run():
	db = connect()
	print("Tracker bot ready. Type 'help' for commands or 'quit' to exit.")
	try:
		while True:
			try:
				message = input("You: ").strip()
			except (EOFError, KeyboardInterrupt):
				print("\nGoodbye.")
				break

			if not message:
				continue
			category = category_command(message)
			if category is not None:
				command = category
				argument = ""
			else:
				command, _, argument = message.partition(" ")
				command = command.lower()
				argument = argument.strip()

			if command in {"quit", "exit", "bye"}:
				print("Goodbye.")
				break
			elif command in {"help", "?"}:
				print(
					"Please choose one of the following type of data:"
					"\n Core"
					"\n Adv"
					"\n E. Coli"
					"\n RIP"
					"\n OB"
				)
			elif command in {"core", "adv", "e_coli", "rip", "ob"}:
				names = {
					"core": "Core",
					"adv": "Adv",
					"e_coli": "E. Coli",
					"rip": "RIP",
					"ob": "OB",
				}
				print(f"{names[command]} data selected.")
			elif command == "add":
				fields = [part.strip() for part in argument.split("|", 3)]
				if not fields[0]:
					print("Please provide a record name.")
					continue
				fields += [""] * (4 - len(fields))
				db.execute(
					"INSERT INTO records (name, category, details, due_date) VALUES (?, ?, ?, ?)",
					(fields[0], fields[1], fields[2], fields[3]),
				)
				db.commit()
				print("Record added.")
			elif command in {"list", "search"}:
				term = argument if command == "search" else argument
				if term:
					pattern = f"%{term}%"
					rows = db.execute(
						"""SELECT * FROM records WHERE name LIKE ? OR category LIKE ?
						   OR details LIKE ? OR status LIKE ? ORDER BY id DESC""",
						(pattern, pattern, pattern, pattern),
					).fetchall()
				else:
					rows = db.execute("SELECT * FROM records ORDER BY id DESC").fetchall()
				show_records(rows)
			elif command in {"done", "delete"}:
				try:
					record_id = int(argument)
				except ValueError:
					print(f"Usage: {command} <record id>")
					continue
				if command == "done":
					result = db.execute(
						"UPDATE records SET status = 'done' WHERE id = ?", (record_id,)
					)
				else:
					result = db.execute("DELETE FROM records WHERE id = ?", (record_id,))
				db.commit()
				print("Updated." if result.rowcount else "Record not found.")
			else:
				print("I didn't understand. Type 'help' to see available commands.")
	finally:
		db.close()


def main():
	if len(sys.argv) == 1:
		run()
		return

	try:
		arcpy = importlib.import_module("arcpy")
	except ModuleNotFoundError as exc:
		if exc.name != "arcpy":
			raise
		raise RuntimeError(
			"Run this as an ArcGIS Pro Script Tool with workbook, target feature "
			"class, and site feature layer parameters."
		) from exc

	parameters = [arcpy.GetParameterAsText(index) for index in range(3)]
	if not all(parameters):
		raise ValueError(
			"Provide an Excel workbook, target feature class, and site feature layer."
		)
	import_excel(*parameters, arcpy)


if __name__ == "__main__":
	main()
