.PHONY: setup pipeline dashboard

setup:
	python3 -m pip install -r requirements.txt

pipeline:
	python3 load_data.py
	python3 pipeline.py

dashboard:
	python3 -m streamlit run app.py --server.address=0.0.0.0 --server.port=8501
